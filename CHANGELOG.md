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

### Stage 1 fix 3

- `inspect_h5ad.py`: read files written in the legacy (pre-0.7) AnnData layout, where `obs` and `var` are HDF5 compound datasets. Falls back to AnnData backed mode for metadata and cell sampling, so the matrix still stays on disk. Crashed on pertpy's `sciplex3.h5ad`.

## Stage 2a: cell line subset, cell QC, plate lookup

- Analysis dataset fixed to `sciplex3_raw` (24 h, human genes, authors' QC, proliferation scores); reasoning in the README.
- `subset_cell_line`: extracts one cell line in chunks from the backed file, with harmonized metadata (`compound`, `dose_nM`, `replicate`, `is_vehicle`, `condition`) and selected extra columns. Strips stray whitespace from compound names.
- `qc_cells`: per-cell UMIs, genes and percent mitochondrial counts; filters from the config; report with distributions, cells removed per filter, vehicle counts, thin conditions, replicate imbalance and retention by dose; distribution plots.
- `plate_join`: strips the batch suffix from barcodes, matches them to scPerturb's 24 h cells, keeps only unique barcodes with consistent labels, and records whether viability can be normalised per plate.
- `run_pipeline.sh`: conda set up from a configurable module and init script (ISAAC: `anaconda3/2024.06` and `$ANACONDA3_SH`).
- Snakefile: the default config now loads whenever no `--configfile` is given, so `--config key=value` overrides work.

### Stage 2a fix 1

- `qc_cells`: mitochondrial cap is now data-driven by default (`max_pct_mito: auto`, median + 3 MAD per cell line). A fixed 10% cap removed 92% of A549 cells because this sci-RNA-seq3 data has a unimodal mitochondrial fraction centred near 20%. A fixed percent is still accepted.
- QC report lists at most 40 thin conditions (the full set is in `qc_by_condition.tsv`).
- `run_pipeline.sh`: before loading the configured conda module, unloads any other version, removes old conda paths and functions inherited from the submitting shell, then logs the conda version and path in use.

## Stage 2b: pseudobulk, viability, sanity-check embedding

- Methods checked against the authors' code (cole-trapnell-lab/sci-plex): they filter cells on hash quality only. QC filters are now reported but not applied by default (`qc.apply_filters: false`).
- `pseudobulk`: counts summed per compound x dose x replicate, samples under `min_cells_per_condition` flagged; replicate concordance for the whole cell line (paper: r = 0.99) and per compound-dose.
- `viability`: Python translation of the authors' `count_cells` and LL.4 dose-response fit, normalised per culture plate and replicate, using cells before QC. Reports viability per dose, EC50 (only where the curve drops by at least 25%), and the number of compounds halving viability at the top dose (paper: 52 of 188).
- `umap_check`: normalisation, HVGs, PCA, UMAP and Leiden; quantifies the triamcinolone cluster (paper: 95%), the shift of each compound-dose away from vehicle territory (HDAC inhibitors expected on top) and trametinib's proximity to HSP90 inhibitors.
- New conda environment `sc_analysis.yaml` (scanpy 1.13, statsmodels 0.15, leidenalg).

### Stage 2b fix 1

- `sc_analysis.yaml`: Python 3.13 (scanpy 1.13 requires Python >= 3.13; the environment could not be solved with 3.12). Stage 2b was tested locally on Python 3.13.

## Stage 2c: checks against the paper

- `umap_check.py`: embedding now follows the authors' Notebook3. Genes detected in more than 5% of cells for at least one compound, log normalisation by size factor, scaled genes, 25 PCs with `~log(n_umi) + replicate` regressed out, cosine kNN graph with 20 neighbours, UMAP `min_dist` 0.1, Leiden on the residual PCs (resolution 2).
- New kNN enrichment metrics, which do not depend on cluster resolution: how often triamcinolone cells neighbour each other, and how often trametinib cells at 1 uM and above neighbour HSP90-inhibitor cells, each relative to chance.
- Glucocorticoid class is now triamcinolone acetonide only. Prednisone and meprednisone are prodrugs that need hepatic activation, so they are not expected to act in A549.
- New `marker_check` rule: log2 fold change against vehicle from pseudobulk CPM for marker sets set in the config, at each dose and per replicate, with pass or fail at the top dose.
- `viability.py`: per-replicate viability at the top dose; toxic calls where replicates differ by more than `viability.max_replicate_gap` (default 0.5) are flagged and listed.

### Stage 2c fix 1

- `umap_check.py`: the kNN graph from scanpy 1.13 is a `scipy.sparse.csr_array`, which has no `getnnz`; convert to `csr_matrix` and count neighbours from `indptr`. Crashed on the full A549 data.

## Stage 2d: choosing methods on evidence, not by copying

Principle: the paper is the benchmark, not the method. Where our method differs from the authors', a pre-specified test decides which is used.

- `viability.py`: three plate corrections compared on the same wells.
  - `authors`: Poisson GLM effects removed by subtraction. A multiplicative model removed additively, toward the mean of an arbitrary reference plate.
  - `ratio_glm`: the same GLM effects removed by division, consistent with the log link.
  - `ratio_median`: per-plate median scaling, robust to plates that hold many toxic compounds.
  - The correction with the best replicate concordance (Lin's CCC of per-replicate viability over all compound-doses) is used unless `viability.normalisation` names one.
  - The report gives every correction's diagnostics (concordance, replicate bias, wells floored at zero, vehicle CV, toxic count) and lists compounds whose toxic call depends on the correction, with raw cell counts. New output `correction_comparison.tsv`.
- `umap_check.py`: shift measured without clusters. Each compound-dose centroid's distance from vehicle in residual PC space, against 200 same-size random vehicle subsets (distance ratio, empirical p). Replaces the shifted fraction, which at resolution 2 put 19 of 29 clusters in vehicle territory; the shifted fraction is kept for reference.
- `umap_check.py`: trametinib compared with every shifted compound-dose by the direction of its response (cosine of centroid shifts). The kNN measure underestimates proximity for a compound that forms a tight cluster of its own.

## Stage 3: dose-dependent genes and transcriptional potency

- New `dose_response` rule (`dose_response.py`, results in `results/06_dose_response/`).
  - **Cell level, as the authors** (`test_drug_dependence`, Notebook10): for each compound, its cells plus all vehicle cells; genes detected in more than 5% of treated or vehicle cells; quasi-Poisson GLM on `log(dose_nM + 0.01)` with a size-factor offset; Holm over all tests of the dose term (their `p.adjust` default). BH also reported.
  - **Well level**: the same test with wells as samples (counts summed per well, library-size offset, replicate as covariate). Cells in one well are not independent, so the cell-level test can count well-to-well differences as dose effects.
  - The quasi-Poisson fit is vectorised over genes (IRLS); coefficients and standard errors match statsmodels, and p-values use the t distribution, as R's quasi-Poisson summary does.
  - **Transcriptional potency**: the lowest dose whose two-well profile lies farther from vehicle than any vehicle-well pair, compared with the lowest dose where viability falls below 0.75.
- `umap_check.py`: the shift null now uses vehicle wells (one per replicate against the remaining vehicle cells) when the plate lookup is available. The earlier null drew random vehicle cells, ignored well-to-well variation, and called 616 of 752 compound-doses shifted. Shifted means beyond every null distance.
- `viability.py`:
  - adds the authors' own toxicity definition (viability < 0.5 at any dose; their 52 of 188 is that count taken as the union over three cell lines, per Notebook4_Figure3.R)
  - lists a high-confidence toxic set: toxic at the top dose under all three plate corrections
- All rules: the script each rule runs is now one of its inputs. Snakemake's code check covers a rule's shell command, not the scripts it calls, so editing a script alone did not trigger a rerun.

### Stage 3b: potency judged against vehicle-well noise

- Transcriptional potency now comes from the embedding shift (residual PC centroid beyond every vehicle-well pair, computed in the embedding step). The whole-transcriptome distance on two wells it replaces found a response for only 48 of 188 compounds and missed triamcinolone, whose response is focused on fewer genes.
- Cytotoxic dose: cells per well relative to vehicle below every vehicle-well pair (one well per replicate) and below 0.75. A fixed 0.75 alone sat within vehicle-well variation (CV about 0.25).
- Compounds that leave too few cells (< 20) to score transcription from their cytotoxic dose on are counted separately, not as "no transcriptional change".
- The cells-versus-wells plot now uses Holm on both axes; it previously set cell-level Holm against well-level BH.

## Write-up

- README rewritten around results: key findings (reproduced claims and three results beyond the paper), figures, methods and limitations.
- New `collect_figures` rule copies the key figures into `figures/` (`paths.figures`), which is tracked by git so the README can show them. The test configuration writes to `figures_test/`, which is ignored.

## Stage 3c: all three cell lines

- `analysis.cell_lines` is now A549, K562 and MCF7.
- New `cross_line` rule (`cross_line.py`, results in `results/07_cross_line/`, figure `figures/cross_line.png`):
  - toxic compounds by the authors' definition (fitted viability < 0.5 at any dose, union over lines), under each plate correction; the paper reports 52 of 188
  - compounds toxic in one line only (paper example: bosutinib in K562)
  - dose-dependent genes in at least one line; the paper reports 6,238
- `viability.py`: `correction_comparison.tsv` adds each compound's lowest viability at any dose per correction, and the high-confidence flag.
- `subset_cell_line`, `umap_check` and `dose_response` retry once with double the memory if a job fails, since the K562 and MCF7 subsets can be larger than A549.

## Stage 4: stress programmes and early warning

- New `stress_programs` rule (`stress_programs.py`, results in `results/08_stress/{cell_line}/`): eight curated programmes (config `stress_programs`) scored per compound-dose from well pseudobulk as mean z against vehicle wells. A programme counts as activated beyond every vehicle-well pair, and each programme's correlation with viability is reported.
- New `early_warning` rule (`early_warning.py`, results in `results/09_early_warning/`, figure `figures/early_warning.png`):
  - Positives: compounds first cytotoxic at the top dose. Negatives: never cytotoxic, viability >= 0.75 throughout.
  - Features are taken one dose below the top.
  - Compares six logistic models (cell line only; viability; shift; programmes; programmes + viability; all) by AUROC under repeated cross-validation grouped by compound, with label permutations within each line, plus each signal on its own in its expected direction.
  - Checked on synthetic data with one informative programme: it is recovered (AUROC 0.85), and the uninformative signals stay at 0.5.
- README: stage 4 in the pipeline table, methods and limitations.

### Stage 4b: early warning where the cell count is still normal

- `early_warning.py` repeats every model on compounds whose viability at the feature dose is at least `early_warning.hard_min_viability` (0.9). There the cell count carries little warning by construction, so this asks whether transcription sees toxicity that counting cannot yet.
- Adds a shift + programmes model and permutation tests for the shift and programme models; the figure shows both analyses.
- README: stage 4 findings (all compounds), figures and limitations.

## Stage 5: predicting a held-out compound's response from its structure

- New `fetch_smiles` rule (`fetch_smiles.py`): resolves each compound name to a SMILES structure through PubChem, trying the full name, the name without salt words, the part before the brackets and each alias inside them, then keeping the largest fragment to drop counter-ions. Results are cached (`results/10_prediction/smiles_cache.tsv`), so a rerun queries only what is missing, and `config/curated_smiles.tsv` overrides any name PubChem cannot resolve.
- New `predict_response` rule (`predict_response.py`, results in `results/10_prediction/`, figure `figures/prediction.png`): predicts toxicity (viability below 0.5 at any dose) and the transcriptional shift of held-out compounds from Morgan fingerprints and physicochemical descriptors, with the cell line always included so that a cell-line-only model is the baseline. Feature sets (target class, fingerprint, descriptors, combinations) and models (logistic or ridge, random forest) are compared on the same folds, holding out by compound and separately by Bemis-Murcko scaffold.
- New `cheminformatics.yaml` environment (RDKit, scikit-learn).
- Checked on 60 real molecules from three scaffold families with family-driven toxicity: structure-based features recover it (AUROC 0.81 against a 0.49 cell-line baseline), and descriptors degrade under scaffold holdout (0.71) as expected, while fingerprints hold up.
- README rewritten as a narrative: the question the screen can answer, what reproduces, the three results that go beyond the paper, and prediction from structure.

### Stage 5b: holdout schemes that actually test generalisation

- `predict_response.py` adds two holdout schemes: Butina clusters of Tanimoto distance (`prediction.tanimoto_cutoff`, default 0.4), which keeps genuine analogues in the same fold, and target class, which leaves a whole mechanism unseen in training.
- Scaffold holdout is kept but no longer described as the hard test: 169 of 188 compounds have their own Murcko scaffold, so it is close to holding out single compounds. The report and README say so.
- Adds descriptor importances from a random forest fitted on all rows, and simplifies the figure to one bar per holdout scheme using the better model per cell.
- Checked on the synthetic panel where toxicity is entirely family-driven: performance collapses from 0.82 to around 0.3 to 0.5 under target-class holdout, so the scheme discriminates as intended.
- README: stage 5 results, the dissociation between predicting transcriptional magnitude and predicting toxicity, and the scaffold caveat.

### Stage 5c: similarity cutoffs and the corrected reading of stage 5

- `predict_response.py` takes a list of Butina cutoffs (`prediction.tanimoto_cutoffs`, default 0.4 and 0.7) and reports one similarity holdout per value, with the cluster count, so a scheme that leaves mostly singletons is visible rather than assumed to be strict.
- The report notes that under target-class holdout the target-class feature is uninformative by construction.
- README: the stage 5 conclusion is corrected, with a table showing how performance falls as the holdout is made stricter. Transcriptional-shift prediction looked robust under scaffold and similarity holdout, but those schemes are near-singleton on this diverse panel; under target-class holdout it falls from r = 0.61 to 0.23, so most of the signal was family recognition. Toxicity prediction is weaker (AUROC 0.65) but descriptor-driven and nearly unchanged under target-class holdout (0.61), so it generalises to unseen mechanisms.

### README: at-a-glance summary

- Adds a scale and methods table near the top (workflow, single-cell, statistics, machine learning, cheminformatics, validation), so the technical content is visible without reading the methods section.

