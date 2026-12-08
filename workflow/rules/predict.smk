# Stage 5: predicting a held-out compound's response from its chemical structure.


rule fetch_smiles:
    """Look up each compound's structure by name from PubChem (cached; curated file wins)."""
    input:
        code=f"{workflow.basedir}/scripts/fetch_smiles.py",
        scores=expand(f"{RES}/08_stress/{{cl}}/programme_scores.tsv", cl=CELL_LINES),
    output:
        smiles=f"{RES}/10_prediction/compound_smiles.tsv",
        report=f"{RES}/10_prediction/smiles_report.md",
    params:
        curated=config.get("prediction", {}).get("curated_smiles", ""),
        curated_arg=lambda w: (f"--curated {config['prediction']['curated_smiles']}"
                               if config.get("prediction", {}).get("curated_smiles") else ""),
        cache=f"{RES}/10_prediction/smiles_cache.tsv",
    log:
        f"{LOGS}/fetch_smiles.log",
    conda:
        "../envs/cheminformatics.yaml"
    retries: 2
    resources:
        mem_mb=4000,
        runtime=60,
    shell:
        "python {input.code} --compounds {input.scores} {params.curated_arg} --cache {params.cache} "
        "--out {output.smiles} --out-report {output.report} > {log} 2>&1"


rule predict_response:
    """Toxicity and transcriptional shift of held-out compounds, from fingerprints and descriptors."""
    input:
        code=f"{workflow.basedir}/scripts/predict_response.py",
        scores=expand(f"{RES}/08_stress/{{cl}}/programme_scores.tsv", cl=CELL_LINES),
        smiles=rules.fetch_smiles.output.smiles,
    output:
        table=f"{RES}/10_prediction/compound_features.tsv",
        plot=f"{RES}/10_prediction/prediction.png",
        report=f"{RES}/10_prediction/prediction_report.md",
        info=f"{RES}/10_prediction/prediction_summary.json",
        figure=f"{FIGS}/prediction.png",
    params:
        pr=config.get("prediction", {}),
    log:
        f"{LOGS}/predict_response.log",
    conda:
        "../envs/cheminformatics.yaml"
    threads: 4
    resources:
        mem_mb=16000,
        runtime=120,
        cpus_per_task=4,
    shell:
        "python {input.code} --scores {input.scores} --smiles {input.smiles} "
        "--toxic-threshold {params.pr[toxic_threshold]} --n-bits {params.pr[n_bits]} "
        "--n-repeats {params.pr[n_repeats]} --tanimoto-cutoffs {params.pr[tanimoto_cutoffs]} --seed {params.pr[seed]} "
        "--out-table {output.table} --out-plot {output.plot} --out-report {output.report} "
        "--out-json {output.info} > {log} 2>&1 && cp {output.plot} {output.figure}"
