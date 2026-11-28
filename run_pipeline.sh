#!/bin/bash
# One-command launcher for the whole pipeline on SLURM.
#
#   sbatch run_pipeline.sh                                          # full run
#   sbatch run_pipeline.sh --configfile config/config_test.yaml     # quick test
#   sbatch run_pipeline.sh --dry-run                                # show the plan only
#
# Any extra arguments are passed straight to snakemake.
#
# This job is the lightweight "head" process: it creates the Snakemake
# environment if needed, then Snakemake submits every rule as its own SLURM
# job and builds each rule's conda environment on first use. Rerunning
# resumes where it stopped.
#
# >>> HPC SETTINGS: edit the account, partition and QOS below, and the same
#     values in profiles/slurm/config.yaml. <<<
#SBATCH --job-name=sciplex_head
#SBATCH --account=acf-utk0009
#SBATCH --partition=condo-rmccord
#SBATCH --qos=condo
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=24:00:00
#SBATCH --output=logs/head_%j.out
#SBATCH --error=logs/head_%j.out

set -euo pipefail

# Run from the repo root no matter where sbatch was called.
cd "${SLURM_SUBMIT_DIR:-$(dirname "$(readlink -f "$0")")}"
if [[ ! -f workflow/Snakefile ]]; then
    echo "Submit this script from the repository root." >&2
    exit 1
fi
mkdir -p logs

# Make conda available. On ISAAC-NG it comes from a module.
if ! command -v conda >/dev/null 2>&1; then
    module load anaconda3 2>/dev/null || module load miniforge3 2>/dev/null || {
        echo "conda not found and no anaconda3/miniforge3 module; install Miniforge first." >&2
        exit 1
    }
fi
source "$(conda info --base)/etc/profile.d/conda.sh"

# Snakemake lives in an environment inside the repo, so nothing touches the
# user's own conda environments. It is rebuilt when its spec changes.
ENV_DIR=.snakemake/launcher-env
ENV_SPEC=workflow/envs/snakemake.yaml
SPEC_HASH=$(sha256sum "$ENV_SPEC" | cut -c1-16)
if [[ ! -x "$ENV_DIR/bin/snakemake" || "$(cat "$ENV_DIR/.spec_hash" 2>/dev/null)" != "$SPEC_HASH" ]]; then
    echo "[$(date)] creating Snakemake environment from $ENV_SPEC"
    rm -rf "$ENV_DIR"
    conda env create --yes --prefix "$ENV_DIR" --file "$ENV_SPEC"
    echo "$SPEC_HASH" > "$ENV_DIR/.spec_hash"
fi
conda activate "$ENV_DIR"

echo "[$(date)] snakemake $(snakemake --version) on $(hostname)"
snakemake --profile profiles/slurm "$@"
echo "[$(date)] pipeline finished"
