# snakemake-sciplex-perturbation-modeling

Dose-dependent single-cell transcriptional responses to 188 compounds, reanalysed from the public sci-Plex3 screen (Srivatsan et al., *Science* 2020) with an end-to-end Snakemake pipeline. Every published claim used here is checked against the authors' own code, and where a method choice changes the answer, the choice is made by a test stated in advance rather than copied.

> **Status:** stages 1 to 3 complete for A549 (143,015 cells, 188 compounds, 4 doses from 10 nM to 10 µM, 1,536 wells). Stress-programme scoring, a model that predicts responses to held-out compounds, and the K562 and MCF7 lines are next. See [CHANGELOG.md](CHANGELOG.md).

## 🔑 Key findings

**The published results reproduce.**
- Replicate agreement of aggregate profiles: Pearson r = 0.999 (paper: 0.99).
- Triamcinolone acetonide forms its own cluster, 93% triamcinolone (paper: 95%). Its cells neighbour each other 103 times more often than chance.
- HDAC inhibitors give the strongest response: 19 of the 20 most shifted compound-doses, rising steeply with dose.
- Trametinib responds like the HSP90 inhibitors, as the paper reports (two HSP90 inhibitors rank 4th and 5th most similar of 276 responding compound-doses). The most similar response of all is another MEK inhibitor (SL-327), followed by inhibitors of growth factor receptors upstream of MEK (lapatinib, pelitinib, crizotinib), so the measure recovers the pathway.
- Four marker programmes move as expected: glucocorticoid targets up with triamcinolone (FKBP5 +3.7 log2FC), ACLY and ACSS2 up with HDAC inhibitors, ERK targets down with trametinib (DUSP6 -3.6), heat shock genes up with HSP90 inhibitors.

**Three results go beyond the paper.**

1. **The published viability correction inflates toxicity calls.** The authors remove plate effects estimated with a log-link (multiplicative) model by subtraction. Low-count wells on high-yield plates are pushed to zero. Compared with two corrections consistent with the model, theirs calls 55 compounds toxic in A549 against 15 to 17, floors 76 wells at zero against none, and leaves vehicle wells more variable (CV 0.34 against 0.25). Raw cell counts, with no correction model at all, agree with the lower figures. Fifteen compounds are toxic under every correction; these form the high-confidence set.
2. **Treating cells as independent overstates weak responses.** Cells in one well share its handling. With wells as the unit of replication, the number of compound-doses whose transcriptome shifts beyond vehicle falls from 616 to 280 of 752. In the gene-level dose test, strong responders keep most of their genes, while many compounds with 10 to 50 significant genes at cell level have none at well level.
3. **Transcription responds at lower doses than cell death.** Judged against vehicle-well noise, 136 of 188 compounds shift transcription at some dose and 30 reduce cell numbers. Where both occur, transcription comes first for 13 compounds, at the same dose for 12, and later for 3. For AR-42 and CUDC-907 the transcriptome moves at 10 nM and cells die only at 10 µM. Profiling flags activity well below cytotoxic doses, the case for transcriptomics in early safety screening.

Caveats are listed under [Limitations](#-limitations).

## 📊 Figures

| | |
|---|---|
| ![Embedding](figures/A549_embedding.png) | **Embedding built with the authors' settings.** Compound classes, HDAC inhibitors by dose, the triamcinolone, trametinib and HSP90 inhibitor neighbourhoods, proliferation index, clusters, and the most shifted compound-doses. |
| ![Markers](figures/A549_marker_check.png) | **Known marker responses** by dose, as log2 fold change against vehicle. |
| ![Viability](figures/A549_viability.png) | **Viability** at the top dose and dose-response curves for the most toxic compounds, with the plate correction chosen by replicate concordance. |
| ![Dose response](figures/A549_dose_response.png) | **Left:** dose-dependent genes per compound with cells or wells as samples, same correction. **Middle:** viability by dose for the strongest transcriptional responders, with the vehicle-well floor. **Right:** lowest dose with a transcriptional shift against lowest cytotoxic dose. |

## 🧬 Pipeline

| Stage | What it does | Output |
|---|---|---|
| 1. Data and metadata | Downloads both pertpy versions of sci-Plex3, checks file integrity, and reports cell metadata, gene set and whether the matrix holds raw counts | `results/00_inspect/` |
| 2a. Subset and cell QC | Extracts each cell line with harmonized metadata, computes per-cell QC metrics, and looks up plate and well by barcode | `results/01_subset/`, `results/02_qc/` |
| 2b. Pseudobulk and viability | Sums counts per compound, dose and replicate and checks replicate agreement; counts cells per well and fits four-parameter dose-response curves | `results/03_pseudobulk/`, `results/04_viability/` |
| 2c. Checks against the paper | Embedding with the authors' settings, neighbourhood enrichment, known marker genes from pseudobulk | `results/05_embedding/` |
| 2d. Methods chosen on evidence | Three plate corrections compared, the one with the best replicate concordance used; each compound-dose's shift from vehicle measured without clustering, against vehicle wells | `results/04_viability/`, `results/05_embedding/` |
| 3. Dose-dependent genes and potency | Quasi-Poisson dose test per gene with cells as samples (the authors' test) and with wells as samples; lowest dose with a transcriptional shift against lowest cytotoxic dose | `results/06_dose_response/` |

Every stage writes a markdown report next to its tables, stating its numbers and the published figure it is compared with.

## 🚀 Reproduce it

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

Any extra arguments go straight to Snakemake, for example `--dry-run` to see the planned jobs. If a run stops, submitting it again resumes where it stopped. Each rule lists the script it runs as an input, so editing a script reruns that step and everything downstream of it.

## 🔬 Methods

**Data.** pertpy offers two versions of the screen. `sciplex3_raw` (used for analysis) holds the authors' processed object: raw counts for 581,777 cells from the 24 hour treatment over 58,347 human genes, with their cell cycle scores and proliferation index. `srivatsan_2020_sciplex3` (scPerturb, 799,317 cells) adds a 72 hour experiment, unlabeled cells and mouse genes, but records plate and well; it is used only to look up plate and well by barcode. Every A549, K562 and MCF7 cell matched with consistent labels.

**Cell filtering.** As in the authors' code, no mitochondrial or UMI filter is applied (`qc.apply_filters: false`). The mitochondrial fraction is a single broad peak near 20%, so a common fixed cut-off of 10% would discard most good cells; the QC report shows what each optional filter would remove.

**Viability.** Cells are counted per well. Plate effects are removed by each of three corrections: the authors' (Poisson model, subtracted), a ratio form of the same model, and per-plate median scaling. The one under which the two replicates agree best (Lin's concordance over all compound-doses) is used, and all three are reported. A four-parameter log-logistic curve is fitted per compound with vehicle wells at dose zero.

**Embedding.** As in the authors' code: genes detected in more than 5% of cells for some compound, log normalisation, 25 PCs with sequencing depth and replicate regressed out, cosine distance with 20 neighbours. A compound-dose's shift is its centroid distance from vehicle in that space, compared with every pairing of one vehicle well per replicate against the remaining vehicle cells.

**Dose-dependent genes.** As in the authors' `test_drug_dependence`: for each compound, its cells plus all vehicle cells, genes detected in more than 5% of either, a quasi-Poisson GLM per gene on log(dose + 0.01) with a size-factor offset, Holm correction over all tests. The same test is repeated with wells as samples (counts summed per well, replicate as covariate). The fit is vectorised over genes and matches statsmodels coefficients and standard errors.

**Potency.** The lowest transcriptional dose is the lowest dose whose shift lies beyond every vehicle-well pair. The lowest cytotoxic dose is the lowest dose whose cells per well, relative to vehicle, fall below every vehicle-well pair and below 0.75.

## ⚠️ Limitations

- 10 nM is the lowest dose tested, so many compounds respond at the floor; fold differences between transcriptional and cytotoxic doses are lower bounds.
- Part of the gap between transcription and cytotoxicity reflects measurement power: about 100 cells per well is a noisy readout of viability, while hundreds of cells across thousands of genes is a sensitive readout of transcription.
- Single-dose calls can still be noise. Mocetinostat is called cytotoxic at 10 nM but keeps 0.88 viability at the top dose.
- The well-level test has about 40 samples per compound and less power than the cell-level test, so a gene missing at well level is not proof of a false positive.
- The paper's 52 of 188 toxic compounds is, per the authors' code, a union over three cell lines (viability below 0.5 at any dose in A549, K562 or MCF7). A549 alone is not directly comparable; K562 and MCF7 are next.
- Cell counts from hashing measure recovered cells, which reflects viability but also capture and hash quality.

## 🗂️ Repository layout

```
config/            analysis settings (datasets, thresholds, models)
profiles/slurm/    cluster settings for Snakemake
workflow/
  Snakefile        entry point
  rules/           one file per stage
  envs/            conda environment for each rule
  scripts/         Python scripts called by the rules
figures/           key figures copied by the pipeline
run_pipeline.sh    one-command SLURM launcher
```

`data/`, `results/` and `logs/` are created by the pipeline and are not tracked by git.

## 📚 Data and citation

Srivatsan SR, McFaline-Figueroa JL, Ramani V, et al., Trapnell C. Massively multiplex chemical transcriptomics at single-cell resolution. *Science* 367(6473):45-51 (2020). doi:10.1126/science.aax6234

Authors' code: [cole-trapnell-lab/sci-plex](https://github.com/cole-trapnell-lab/sci-plex). Raw data: GEO [GSE139944](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE139944). Processed `.h5ad` files: [pertpy](https://github.com/scverse/pertpy) data loaders, including the [scPerturb](https://projects.sanderlab.org/scperturb/) harmonized version.

## License

MIT
