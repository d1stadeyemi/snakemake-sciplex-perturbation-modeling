# Stage 4: stress programmes, their link to viability, and early warning of toxicity.

import json


rule stress_programs:
    """Stress-programme scores per compound-dose against vehicle wells, with viability and shift."""
    input:
        code=f"{workflow.basedir}/scripts/stress_programs.py",
        h5ad=rules.qc_cells.output.h5ad,
        plate=[f"{RES}/01_subset/plate_map.parquet"] if PLATE_SOURCE else [],
        wells=rules.viability.output.wells,
        shift=rules.umap_check.output.shift,
    output:
        scores=f"{RES}/08_stress/{{cell_line}}/programme_scores.tsv",
        plot=f"{RES}/08_stress/{{cell_line}}/stress_programmes.png",
        report=f"{RES}/08_stress/{{cell_line}}/stress_report.md",
        info=f"{RES}/08_stress/{{cell_line}}/stress_summary.json",
        figure=f"{FIGS}/{{cell_line}}_stress_programmes.png",
    params:
        plate_args=lambda w, input: f"--plate-map {input.plate[0]}" if input.plate else "",
        programs=lambda w: json.dumps(config.get("stress_programs", {})),
    log:
        f"{LOGS}/stress_programs/{{cell_line}}.log",
    conda:
        "../envs/sc_analysis.yaml"
    retries: 1
    resources:
        mem_mb=lambda wc, attempt: 48000 * attempt,
        runtime=60,
    shell:
        "python {input.code} --h5ad {input.h5ad} {params.plate_args} --well-counts {input.wells} "
        "--embedding-shift {input.shift} --programs-json {params.programs:q} "
        "--out-scores {output.scores} --out-plot {output.plot} --out-report {output.report} "
        "--out-json {output.info} > {log} 2>&1 && cp {output.plot} {output.figure}"


rule early_warning:
    """Does transcription one dose below the top predict toxicity that appears only at the top dose?"""
    input:
        code=f"{workflow.basedir}/scripts/early_warning.py",
        scores=expand(f"{RES}/08_stress/{{cl}}/programme_scores.tsv", cl=CELL_LINES),
        summaries=expand(f"{RES}/06_dose_response/{{cl}}/compound_summary.tsv", cl=CELL_LINES),
    output:
        table=f"{RES}/09_early_warning/early_warning_rows.tsv",
        plot=f"{RES}/09_early_warning/early_warning.png",
        report=f"{RES}/09_early_warning/early_warning_report.md",
        info=f"{RES}/09_early_warning/early_warning_summary.json",
        figure=f"{FIGS}/early_warning.png",
    params:
        ew=config.get("early_warning", {}),
    log:
        f"{LOGS}/early_warning.log",
    conda:
        "../envs/sc_analysis.yaml"
    resources:
        mem_mb=8000,
        runtime=60,
    shell:
        "python {input.code} --scores {input.scores} --summaries {input.summaries} "
        "--nontoxic-min {params.ew[nontoxic_min_viability]} --hard-min-viability {params.ew[hard_min_viability]} "
        "--n-repeats {params.ew[n_repeats]} "
        "--n-perm {params.ew[n_permutations]} --seed {params.ew[seed]} "
        "--out-table {output.table} --out-plot {output.plot} --out-report {output.report} "
        "--out-json {output.info} > {log} 2>&1 && cp {output.plot} {output.figure}"
