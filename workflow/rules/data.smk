# Stage 1: data acquisition and metadata inspection.


localrules:
    compare_datasets,


rule download_dataset:
    """Download one public .h5ad file, resuming partial downloads, and record its checksum."""
    output:
        h5ad=f"{DATA}/raw/{{dataset}}.h5ad",
        sha=f"{DATA}/raw/{{dataset}}.h5ad.sha256",
    params:
        url=lambda w: config["datasets"][w.dataset]["url"],
    log:
        f"{LOGS}/download_dataset/{{dataset}}.log",
    conda:
        "../envs/download.yaml"
    retries: 2
    resources:
        mem_mb=2000,
        runtime=240,
    shell:
        r"""
        set -euo pipefail
        exec > {log} 2>&1
        echo "[$(date)] downloading {params.url}"
        curl --location --fail --retry 5 --retry-delay 30 --continue-at - \
             --silent --show-error --output {output.h5ad}.part {params.url}
        # every HDF5 file starts with the bytes \x89HDF
        if [ "$(head -c 4 {output.h5ad}.part | tail -c 3)" != "HDF" ]; then
            echo "downloaded file is not HDF5"; rm -f {output.h5ad}.part; exit 1
        fi
        mv {output.h5ad}.part {output.h5ad}
        sha256sum {output.h5ad} > {output.sha}
        ls -lh {output.h5ad}
        echo "[$(date)] done"
        """


rule inspect_dataset:
    """Report metadata, gene set and count type without loading the full matrix."""
    input:
        code=f"{workflow.basedir}/scripts/inspect_h5ad.py",
        h5ad=rules.download_dataset.output.h5ad,
    output:
        report=f"{RES}/00_inspect/{{dataset}}/report.txt",
        summary=f"{RES}/00_inspect/{{dataset}}/summary.json",
        obs=f"{RES}/00_inspect/{{dataset}}/obs.parquet",
        var=f"{RES}/00_inspect/{{dataset}}/var.parquet",
        conditions=f"{RES}/00_inspect/{{dataset}}/conditions.tsv",
    params:
        outdir=lambda w, output: os.path.dirname(output.report),
        n_sample=config["inspect"]["n_sample_cells"],
        seed=config["inspect"]["seed"],
    log:
        f"{LOGS}/inspect_dataset/{{dataset}}.log",
    conda:
        "../envs/inspect.yaml"
    resources:
        mem_mb=32000,
        runtime=60,
    shell:
        "python {input.code} "
        "--h5ad {input.h5ad} --outdir {params.outdir} "
        "--n-sample {params.n_sample} --seed {params.seed} > {log} 2>&1"


rule compare_datasets:
    """Side-by-side table of all inspected datasets, to choose which version to build on."""
    input:
        summaries=expand(f"{RES}/00_inspect/{{dataset}}/summary.json", dataset=DATASETS),
        code=f"{workflow.basedir}/scripts/compare_inspections.py",
    output:
        f"{RES}/00_inspect/comparison.md",
    params:
        names=DATASETS,
    log:
        f"{LOGS}/compare_datasets.log",
    conda:
        "../envs/inspect.yaml"
    shell:
        "python {input.code} "
        "--summaries {input.summaries} --names {params.names} --out {output} > {log} 2>&1"
