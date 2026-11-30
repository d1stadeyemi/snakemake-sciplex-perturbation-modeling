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
    resources:
        mem_mb=96000,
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
