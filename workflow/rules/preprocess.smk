# Stage 2a: cell line subset, cell QC and plate lookup.

ANA = config["analysis"]
QC = config["qc"]
SOURCE = ANA["source_dataset"]
PLATE_SOURCE = ANA.get("plate_source")
CELL_LINES = ANA["cell_lines"]


wildcard_constraints:
    cell_line="|".join(CELL_LINES),


rule subset_cell_line:
    """Extract one cell line with harmonized metadata (raw counts kept)."""
    input:
        code=f"{workflow.basedir}/scripts/subset_cell_line.py",
        h5ad=f"{DATA}/raw/{SOURCE}.h5ad",
    output:
        h5ad=f"{RES}/01_subset/{{cell_line}}/cells.h5ad",
        summary=f"{RES}/01_subset/{{cell_line}}/cells_per_condition.tsv",
        info=f"{RES}/01_subset/{{cell_line}}/subset_summary.json",
    params:
        cols=ANA["columns"],
        rep=lambda w: ANA["columns"].get("replicate") or "null",
        vehicle=ANA["vehicle_label"],
        factor=ANA.get("dose_to_nM", 1),
        keep=" ".join(ANA.get("keep_obs", [])),
    log:
        f"{LOGS}/subset_cell_line/{{cell_line}}.log",
    conda:
        "../envs/sc_core.yaml"
    retries: 1
    resources:
        mem_mb=lambda wc, attempt: 48000 * attempt,
        runtime=90,
    shell:
        "python {input.code} --h5ad {input.h5ad} --cell-line {wildcards.cell_line} "
        "--col-cell-line {params.cols[cell_line]} --col-compound {params.cols[compound]} "
        "--col-dose {params.cols[dose]} --col-replicate {params.rep} "
        "--vehicle-label '{params.vehicle}' --dose-to-nM {params.factor} --keep-obs {params.keep} "
        "--out-h5ad {output.h5ad} --out-summary {output.summary} --out-json {output.info} > {log} 2>&1"


rule qc_cells:
    """Per-cell QC metrics, filtering, report and plots."""
    input:
        code=f"{workflow.basedir}/scripts/qc_cells.py",
        h5ad=rules.subset_cell_line.output.h5ad,
    output:
        h5ad=f"{RES}/02_qc/{{cell_line}}/cells_qc.h5ad",
        metrics=f"{RES}/02_qc/{{cell_line}}/qc_metrics.parquet",
        conditions=f"{RES}/02_qc/{{cell_line}}/qc_by_condition.tsv",
        report=f"{RES}/02_qc/{{cell_line}}/qc_report.md",
        plot=f"{RES}/02_qc/{{cell_line}}/qc_distributions.png",
        info=f"{RES}/02_qc/{{cell_line}}/qc_summary.json",
    params:
        qc=QC,
        mads=QC.get("mito_n_mads", 3),
        apply=str(QC.get("apply_filters", False)).lower(),
    log:
        f"{LOGS}/qc_cells/{{cell_line}}.log",
    conda:
        "../envs/sc_core.yaml"
    resources:
        mem_mb=32000,
        runtime=60,
    shell:
        "python {input.code} --h5ad {input.h5ad} "
        "--max-pct-mito {params.qc[max_pct_mito]} --mito-n-mads {params.mads} "
        "--max-counts-quantile {params.qc[max_counts_quantile]} "
        "--min-genes {params.qc[min_genes]} --min-cells-per-condition {params.qc[min_cells_per_condition]} "
        "--apply-filters {params.apply} "
        "--out-h5ad {output.h5ad} --out-metrics {output.metrics} --out-conditions {output.conditions} "
        "--out-report {output.report} --out-plot {output.plot} --out-json {output.info} > {log} 2>&1"


if PLATE_SOURCE:

    rule plate_join:
        """Plate and well for analysis cells, looked up by barcode in the plate source."""
        input:
            analysis=f"{RES}/00_inspect/{SOURCE}/obs.parquet",
            plate=f"{RES}/00_inspect/{PLATE_SOURCE}/obs.parquet",
            code=f"{workflow.basedir}/scripts/plate_join.py",
        output:
            mapping=f"{RES}/01_subset/plate_map.parquet",
            report=f"{RES}/01_subset/plate_join_report.md",
            info=f"{RES}/01_subset/plate_join_summary.json",
        params:
            a=ANA["columns"],
            p=ANA.get("plate_columns", {}),
            t=ANA.get("plate_time", 24),
            rate=ANA.get("plate_min_match_rate", 0.9),
            veh=ANA["vehicle_label"],
        log:
            f"{LOGS}/plate_join.log",
        conda:
            "../envs/sc_core.yaml"
        resources:
            mem_mb=16000,
            runtime=30,
        shell:
            "python {input.code} --analysis-obs {input.analysis} --plate-obs {input.plate} "
            "--a-cols {params.a[cell_line]} {params.a[compound]} {params.a[dose]} {params.a[replicate]} "
            "--p-cols {params.p[cell_line]} {params.p[compound]} {params.p[dose]} {params.p[replicate]} "
            "{params.p[plate]} {params.p[well]} --p-time-col {params.p[time]} --p-time {params.t} "
            "--vehicle-labels '{params.veh}' Vehicle control --min-match-rate {params.rate} "
            "--out-map {output.mapping} --out-report {output.report} --out-json {output.info} > {log} 2>&1"
