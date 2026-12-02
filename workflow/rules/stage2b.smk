# Stage 2b: pseudobulk, viability (authors' method) and sanity-check embedding.

import json


rule pseudobulk:
    """Sum counts per compound x dose x replicate; replicate concordance checks."""
    input:
        code=f"{workflow.basedir}/scripts/pseudobulk.py",
        h5ad=rules.qc_cells.output.h5ad,
    output:
        h5ad=f"{RES}/03_pseudobulk/{{cell_line}}/pseudobulk.h5ad",
        samples=f"{RES}/03_pseudobulk/{{cell_line}}/samples.tsv",
        concordance=f"{RES}/03_pseudobulk/{{cell_line}}/replicate_concordance.tsv",
        plot=f"{RES}/03_pseudobulk/{{cell_line}}/replicate_concordance.png",
        report=f"{RES}/03_pseudobulk/{{cell_line}}/pseudobulk_report.md",
        info=f"{RES}/03_pseudobulk/{{cell_line}}/pseudobulk_summary.json",
    params:
        min_cells=QC["min_cells_per_condition"],
    log:
        f"{LOGS}/pseudobulk/{{cell_line}}.log",
    conda:
        "../envs/sc_analysis.yaml"
    resources:
        mem_mb=32000,
        runtime=60,
    shell:
        "python {input.code} --h5ad {input.h5ad} --min-cells {params.min_cells} "
        "--out-h5ad {output.h5ad} --out-samples {output.samples} --out-concordance {output.concordance} "
        "--out-plot {output.plot} --out-report {output.report} --out-json {output.info} > {log} 2>&1"


rule viability:
    """Cell-count viability per compound and dose (after the authors' bin/dose_response.R; plate correction chosen by replicate concordance)."""
    input:
        code=f"{workflow.basedir}/scripts/viability.py",
        h5ad=rules.subset_cell_line.output.h5ad,
        plate=[f"{RES}/01_subset/plate_map.parquet", f"{RES}/01_subset/plate_join_summary.json"]
        if PLATE_SOURCE
        else [],
    output:
        wells=f"{RES}/04_viability/{{cell_line}}/well_counts.tsv",
        fits=f"{RES}/04_viability/{{cell_line}}/dose_response_fits.tsv",
        doses=f"{RES}/04_viability/{{cell_line}}/viability_by_dose.tsv",
        plot=f"{RES}/04_viability/{{cell_line}}/viability.png",
        report=f"{RES}/04_viability/{{cell_line}}/viability_report.md",
        info=f"{RES}/04_viability/{{cell_line}}/viability_summary.json",
        compare=f"{RES}/04_viability/{{cell_line}}/correction_comparison.tsv",
    params:
        plate_args=lambda w, input: (f"--plate-map {input.plate[0]} --plate-summary {input.plate[1]}"
                                     if input.plate else ""),
        thr=config.get("viability", {}).get("toxic_threshold", 0.5),
        gap=config.get("viability", {}).get("max_replicate_gap", 0.5),
        norm=config.get("viability", {}).get("normalisation", "auto"),
    log:
        f"{LOGS}/viability/{{cell_line}}.log",
    conda:
        "../envs/sc_analysis.yaml"
    resources:
        mem_mb=16000,
        runtime=30,
    shell:
        "python {input.code} --h5ad {input.h5ad} {params.plate_args} --toxic-threshold {params.thr} "
        "--max-replicate-gap {params.gap} --normalisation {params.norm} --out-compare {output.compare} "
        "--out-wells {output.wells} --out-fits {output.fits} --out-doses {output.doses} "
        "--out-plot {output.plot} --out-report {output.report} --out-json {output.info} > {log} 2>&1"


rule umap_check:
    """Sanity-check embedding and quantitative comparison with the paper's known responses."""
    input:
        code=f"{workflow.basedir}/scripts/umap_check.py",
        h5ad=rules.qc_cells.output.h5ad,
        plate=[f"{RES}/01_subset/plate_map.parquet"] if PLATE_SOURCE else [],
    output:
        coords=f"{RES}/05_embedding/{{cell_line}}/umap_coords.parquet",
        shift=f"{RES}/05_embedding/{{cell_line}}/shifted_fraction.tsv",
        plot=f"{RES}/05_embedding/{{cell_line}}/umap_check.png",
        report=f"{RES}/05_embedding/{{cell_line}}/umap_report.md",
        info=f"{RES}/05_embedding/{{cell_line}}/umap_summary.json",
    params:
        emb=config.get("embedding", {}),
        plate_args=lambda w, input: f"--plate-map {input.plate[0]}" if input.plate else "",
    log:
        f"{LOGS}/umap_check/{{cell_line}}.log",
    conda:
        "../envs/sc_analysis.yaml"
    threads: 4
    retries: 1
    resources:
        mem_mb=lambda wc, attempt: 64000 * attempt,
        runtime=120,
        cpus_per_task=4,
    shell:
        "OMP_NUM_THREADS={threads} NUMBA_NUM_THREADS={threads} python {input.code} --h5ad {input.h5ad} {params.plate_args} "
        "--min-frac {params.emb[min_frac]} --n-pcs {params.emb[n_pcs]} --n-neighbors {params.emb[n_neighbors]} "
        "--leiden-resolution {params.emb[leiden_resolution]} --seed {params.emb[seed]} "
        "--out-coords {output.coords} --out-shift {output.shift} --out-plot {output.plot} "
        "--out-report {output.report} --out-json {output.info} > {log} 2>&1"


rule marker_check:
    """Canonical marker genes per known mechanism, from pseudobulk (embedding-independent)."""
    input:
        code=f"{workflow.basedir}/scripts/marker_check.py",
        h5ad=rules.pseudobulk.output.h5ad,
    output:
        table=f"{RES}/05_embedding/{{cell_line}}/marker_lfc.tsv",
        plot=f"{RES}/05_embedding/{{cell_line}}/marker_check.png",
        report=f"{RES}/05_embedding/{{cell_line}}/marker_report.md",
        info=f"{RES}/05_embedding/{{cell_line}}/marker_summary.json",
    params:
        markers=lambda w: json.dumps(config.get("markers", [])),
        min_lfc=config.get("marker_min_lfc", 0.5),
    log:
        f"{LOGS}/marker_check/{{cell_line}}.log",
    conda:
        "../envs/sc_analysis.yaml"
    resources:
        mem_mb=16000,
        runtime=20,
    shell:
        "python {input.code} --h5ad {input.h5ad} --markers-json {params.markers:q} --min-lfc {params.min_lfc} "
        "--out-table {output.table} --out-plot {output.plot} --out-report {output.report} --out-json {output.info} > {log} 2>&1"
