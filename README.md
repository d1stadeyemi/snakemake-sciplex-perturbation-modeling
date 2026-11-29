# snakemake-sciplex-perturbation-modeling

Dose-dependent single-cell transcriptional responses to 188 compounds, using the public sci-Plex3 screen (Srivatsan et al., *Science* 2020). The pipeline models how gene expression changes with dose, links those changes to cellular stress pathways and to a cell-count-based viability estimate, and benchmarks models that predict responses to compounds held out from training.

> **Status:** work in progress. Stage 1 (data acquisition and metadata inspection) is in place. Later stages are added as they are built; see [CHANGELOG.md](CHANGELOG.md).

## Reproduce it

The whole analysis runs from one command on a SLURM cluster. All software is installed automatically into per-rule conda environments, and the data are downloaded from public sources.

**Requirements:** a SLURM cluster with conda (Miniforge, Anaconda or a conda module) and internet access from the nodes that run the jobs.

1. Clone the repository.
   ```bash
   git clone https://github.com/d1stadeyemi/snakemake-sciplex-perturbation-modeling.git
   cd snakemake-sciplex-perturbation-modeling
   ```
2. Enter your cluster details (account, partition, QOS) in two places, both marked `HPC SETTINGS`:
   - the `#SBATCH` header of `run_pipeline.sh`
   - `profiles/slurm/config.yaml`
3. Submit.
   ```bash
   sbatch run_pipeline.sh
   ```

To check the setup first, run the small test configuration, which uses the sci-Plex2 pilot dataset and finishes in minutes:

```bash
sbatch run_pipeline.sh --configfile config/config_test.yaml
```

Any extra arguments go straight to Snakemake, for example `--dry-run` to see the planned jobs. If a run stops, submitting it again resumes where it stopped.

## Pipeline stages

| Stage | What it does | Output |
|---|---|---|
| 1. Data and metadata | Downloads both pertpy versions of sci-Plex3, checks file integrity, and reports cell metadata, gene set and whether the matrix holds raw counts, reading only a sample of cells | `results/00_inspect/` |
| 2a. Subset and cell QC | Extracts each cell line with harmonized metadata (compound, dose in nM, replicate, vehicle flag), computes per-cell QC metrics, applies the thresholds in the config, and looks up plate and well by barcode | `results/01_subset/`, `results/02_qc/` |

## Which version of the data

pertpy offers two versions of the sci-Plex3 screen. Stage 1 inspects both, and the comparison decided which one the analysis uses.

- **`sciplex3_raw`** (used for analysis) is the authors' processed object. It holds raw counts for 581,777 cells, all from the 24 hour treatment, over 58,347 human genes. It keeps the authors' cell cycle scores and proliferation index, which help separate changes in the share of dividing cells from direct effects on gene regulation.
- **`srivatsan_2020_sciplex3`** (scPerturb) has 799,317 cells. It also contains a separate 72 hour experiment, about 36,000 cells with no metadata, and 52,636 mouse genes from a combined human and mouse reference. After restricting it to 24 hours, `sciplex3_raw` keeps a median of 91% of its cells per condition, consistent with the authors' additional quality filtering.

scPerturb does record plate and well, which `sciplex3_raw` lacks. The pipeline therefore uses scPerturb only to look up plate and well by cell barcode. The match rate decides whether viability is later normalised per plate or per replicate.

## Repository layout

```
config/            analysis settings (datasets, thresholds, models)
profiles/slurm/    cluster settings for Snakemake
workflow/
  Snakefile        entry point
  rules/           one file per stage
  envs/            conda environment for each rule
  scripts/         Python scripts called by the rules
run_pipeline.sh    one-command SLURM launcher
```

`data/`, `results/` and `logs/` are created by the pipeline and are not tracked by git.

## Data and citation

Srivatsan SR, McFaline-Figueroa JL, Ramani V, et al., Trapnell C. Massively multiplex chemical transcriptomics at single-cell resolution. *Science* 367(6473):45-51 (2020). doi:10.1126/science.aax6234

Raw data: GEO [GSE139944](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE139944). Processed `.h5ad` files: [pertpy](https://github.com/scverse/pertpy) data loaders, including the [scPerturb](https://projects.sanderlab.org/scperturb/) harmonized version.

## License

MIT
