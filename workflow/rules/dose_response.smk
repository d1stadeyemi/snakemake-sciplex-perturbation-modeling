# Stage 3: dose-dependent genes (cell level as the authors did, and well level) and transcriptional potency.


rule dose_response:
    """Quasi-Poisson dose test per compound and gene, cells and wells as samples; transcription vs cytotoxicity."""
    input:
        code=f"{workflow.basedir}/scripts/dose_response.py",
        h5ad=rules.qc_cells.output.h5ad,
        plate=[f"{RES}/01_subset/plate_map.parquet"] if PLATE_SOURCE else [],
        doses=rules.viability.output.doses,
        fits=rules.viability.output.fits,
        wells=rules.viability.output.wells,
        shift=rules.umap_check.output.shift,
    output:
        cell=f"{RES}/06_dose_response/{{cell_line}}/cell_level_tests.parquet",
        well=f"{RES}/06_dose_response/{{cell_line}}/well_level_tests.parquet",
        summary=f"{RES}/06_dose_response/{{cell_line}}/compound_summary.tsv",
        plot=f"{RES}/06_dose_response/{{cell_line}}/dose_response.png",
        report=f"{RES}/06_dose_response/{{cell_line}}/dose_response_report.md",
        info=f"{RES}/06_dose_response/{{cell_line}}/dose_response_summary.json",
    params:
        plate_args=lambda w, input: f"--plate-map {input.plate[0]}" if input.plate else "",
        dr=config.get("dose_response", {}),
    log:
        f"{LOGS}/dose_response/{{cell_line}}.log",
    conda:
        "../envs/sc_analysis.yaml"
    threads: 4
    retries: 1
    resources:
        mem_mb=lambda wc, attempt: 96000 * attempt,
        runtime=360,
        cpus_per_task=4,
    shell:
        "OMP_NUM_THREADS={threads} OPENBLAS_NUM_THREADS={threads} MKL_NUM_THREADS={threads} "
        "python {input.code} --h5ad {input.h5ad} {params.plate_args} "
        "--viability-doses {input.doses} --viability-fits {input.fits} --well-counts {input.wells} "
        "--embedding-shift {input.shift} --min-cells-tx {params.dr[min_cells_tx]} "
        "--min-frac {params.dr[min_frac]} --pseudodose {params.dr[pseudodose]} --alpha {params.dr[alpha]} "
        "--viability-level {params.dr[viability_level]} "
        "--out-cell {output.cell} --out-well {output.well} --out-summary {output.summary} "
        "--out-plot {output.plot} --out-report {output.report} --out-json {output.info} > {log} 2>&1"


rule collect_figures:
    """Copy the key figures into the figures folder (tracked by git) so the README can show them."""
    input:
        replicate=f"{RES}/03_pseudobulk/{{cell_line}}/replicate_concordance.png",
        markers=f"{RES}/05_embedding/{{cell_line}}/marker_check.png",
        umap=f"{RES}/05_embedding/{{cell_line}}/umap_check.png",
        viability=f"{RES}/04_viability/{{cell_line}}/viability.png",
        dose=f"{RES}/06_dose_response/{{cell_line}}/dose_response.png",
    output:
        replicate=f"{FIGS}/{{cell_line}}_replicate_concordance.png",
        markers=f"{FIGS}/{{cell_line}}_marker_check.png",
        umap=f"{FIGS}/{{cell_line}}_embedding.png",
        viability=f"{FIGS}/{{cell_line}}_viability.png",
        dose=f"{FIGS}/{{cell_line}}_dose_response.png",
    log:
        f"{LOGS}/collect_figures/{{cell_line}}.log",
    localrule: True
    conda:
        "../envs/download.yaml"
    shell:
        "cp {input.replicate} {output.replicate} && cp {input.markers} {output.markers} && "
        "cp {input.umap} {output.umap} && cp {input.viability} {output.viability} && cp {input.dose} {output.dose} > {log} 2>&1"


rule cross_line:
    """Toxicity and dose-dependent genes combined across cell lines, as the paper reports them."""
    input:
        code=f"{workflow.basedir}/scripts/cross_line.py",
        comparisons=expand(f"{RES}/04_viability/{{cl}}/correction_comparison.tsv", cl=CELL_LINES),
        summaries=expand(f"{RES}/04_viability/{{cl}}/viability_summary.json", cl=CELL_LINES),
        cell=expand(f"{RES}/06_dose_response/{{cl}}/cell_level_tests.parquet", cl=CELL_LINES),
        well=expand(f"{RES}/06_dose_response/{{cl}}/well_level_tests.parquet", cl=CELL_LINES),
    output:
        table=f"{RES}/07_cross_line/toxicity_by_line.tsv",
        plot=f"{RES}/07_cross_line/cross_line.png",
        report=f"{RES}/07_cross_line/cross_line_report.md",
        info=f"{RES}/07_cross_line/cross_line_summary.json",
        figure=f"{FIGS}/cross_line.png",
    params:
        lines=" ".join(CELL_LINES),
        thr=config.get("viability", {}).get("toxic_threshold", 0.5),
        alpha=config.get("dose_response", {}).get("alpha", 0.05),
    log:
        f"{LOGS}/cross_line.log",
    conda:
        "../envs/sc_analysis.yaml"
    resources:
        mem_mb=32000,
        runtime=30,
    shell:
        "python {input.code} --cell-lines {params.lines} --comparisons {input.comparisons} "
        "--viability-summaries {input.summaries} --cell-tests {input.cell} --well-tests {input.well} "
        "--threshold {params.thr} --alpha {params.alpha} --out-table {output.table} --out-plot {output.plot} "
        "--out-report {output.report} --out-json {output.info} > {log} 2>&1 && cp {output.plot} {output.figure}"
