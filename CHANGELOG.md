# Changelog

Each stage is added on top of the previous one.

## Stage 1: data acquisition and metadata inspection

- Repository layout, one-command SLURM launcher (`run_pipeline.sh`) and Snakemake SLURM profile.
- `download_dataset`: downloads public `.h5ad` files with resume and retries, checks that each is HDF5, records a SHA-256 checksum.
- `inspect_dataset`: reports HDF5 layout, cell metadata columns and their likely roles, gene identifiers, `uns` contents and, from a sample of cells, whether `X`, `raw/X` and each layer hold raw counts. Writes `obs` and `var` as parquet and a cells-per-condition table.
- `compare_datasets`: side-by-side table of the inspected datasets.
- Test configuration on the sci-Plex2 pilot.

### Stage 1 fix 1

- `inspect_h5ad.py`: handle missing values in text columns under pandas 3, where `astype(str)` keeps NaN as missing instead of turning it into the string `"nan"`. Crashed on the sci-Plex2 test data.
- Cells-per-condition table now keeps cells with missing labels instead of dropping them.

### Stage 1 fix 2

- README and Snakefile header: use the GitHub repository name `snakemake-sciplex-perturbation-modeling`.
