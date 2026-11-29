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
# >>> HPC SETTINGS: edit the account, partition and QOS below, the conda
#     settings just after the #SBATCH lines, and the same account values in
#     profiles/slurm/config.yaml. <<<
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

# >>> HPC SETTINGS: how conda is made available on this cluster. <<<
# UTK ISAAC-NG:  module load anaconda3/2024.06 && source $ANACONDA3_SH
# Elsewhere: set CONDA_MODULE to your module name, or leave both empty if
# conda is already on your PATH.
CONDA_MODULE="anaconda3/2024.06"
CONDA_INIT_VAR="ANACONDA3_SH"     # variable the module sets to its init script

# Run from the repo root no matter where sbatch was called.
cd "${SLURM_SUBMIT_DIR:-$(dirname "$(readlink -f "$0")")}"
if [[ ! -f workflow/Snakefile ]]; then
    echo "Submit this script from the repository root." >&2
    exit 1
fi
mkdir -p logs

# Make conda available. Module scripts often read unset variables, so relax -u.
set +u
if [[ -n "$CONDA_MODULE" ]]; then
    type module >/dev/null 2>&1 || source /etc/profile.d/modules.sh 2>/dev/null || true
    # sbatch copies the submitting shell's environment. Clear any conda already
    # loaded there (another module version, an activated env) so it cannot
    # shadow the one configured above.
    base="${CONDA_MODULE%%/*}"
    for _ in 1 2 3 4 5; do
        module list 2>&1 | grep -q "${base}/" || break
        module unload "$base" 2>/dev/null || break
    done
    PATH=$(printf '%s' "$PATH" | tr ':' '\n' | grep -v "/${base}/" | paste -sd: -)
    unset CONDA_EXE CONDA_PREFIX CONDA_SHLVL CONDA_DEFAULT_ENV CONDA_PYTHON_EXE _CE_M _CE_CONDA "$CONDA_INIT_VAR"
    unset -f conda __conda_exe __conda_activate __conda_reactivate __conda_hashr 2>/dev/null || true
    module load "$CONDA_MODULE"
fi
if [[ -n "$CONDA_INIT_VAR" && -n "${!CONDA_INIT_VAR:-}" ]]; then
    source "${!CONDA_INIT_VAR}"
elif command -v conda >/dev/null 2>&1; then
    source "$(conda info --base)/etc/profile.d/conda.sh"
else
    echo "conda not found: set CONDA_MODULE / CONDA_INIT_VAR at the top of this script." >&2
    exit 1
fi
set -u
echo "[$(date)] using $(conda --version) from ${CONDA_EXE:-$(command -v conda)}"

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
