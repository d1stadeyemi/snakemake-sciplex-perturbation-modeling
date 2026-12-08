# snakemake-sciplex-perturbation-modeling

**Which compounds are toxic, at what dose does the transcriptome notice, and can either be predicted in advance?**

A reanalysis of sci-Plex3 (Srivatsan et al., *Science* 2020), a single-cell screen of 188 compounds at four doses in three cancer cell lines, built as an end-to-end Snakemake pipeline that runs on a cluster with one command.

The screen is a good setting for a translational safety question. Each compound was given at 10 nM, 100 nM, 1 µM and 10 µM, and every cell carries both a transcriptome and, through hashing, a count of how many cells survived in its well. So the same experiment reports what a drug does to gene expression and what it does to cell number, at matched doses. That makes it possible to ask when transcription reacts relative to when cells stop growing or die.

### At a glance

| | |
|---|---|
| **Scale** | 188 compounds x 4 doses x 3 cell lines; 380,000 cells, 4,608 wells, 1.1 million compound-by-gene statistical tests |
| **Workflow** | Snakemake 9 on SLURM, per-rule conda environments, one-command deployment, resumable, every script tracked as a rule input so edits reproduce correctly |
| **Single-cell** | scanpy, anndata, scipy.sparse; PCA with covariate regression, kNN graphs, Leiden clustering, UMAP, pseudobulk aggregation |
| **Statistics** | quasi-Poisson GLMs vectorised over genes (validated against statsmodels), four-parameter log-logistic dose-response fitting, Holm and Benjamini-Hochberg correction, Lin's concordance, permutation nulls built from vehicle wells |
| **Machine learning** | scikit-learn: logistic and ridge regression, random forests; grouped cross-validation with four holdout designs, label-permutation nulls, class balancing, feature importances |
| **Cheminformatics** | RDKit: Morgan fingerprints, physicochemical descriptors, Murcko scaffolds, Butina similarity clustering; PubChem name resolution with caching |
| **Validation** | every analysis stage checked against published benchmarks; each new method tested on synthetic data with a known answer before being trusted on real data |

> **Status:** complete for A549, K562 and MCF7. Each stage writes a markdown report stating its numbers next to the published figure it is compared with. See [CHANGELOG.md](CHANGELOG.md) for the development history, including the method choices that changed along the way.

---

## 🔑 What this analysis found

### The published results reproduce

Before building anything new, the pipeline reproduces what the paper reports, using the authors' own settings read from [their code](https://github.com/cole-trapnell-lab/sci-plex) rather than from the figures.

| Claim in the paper | This pipeline |
|---|---|
| Replicate correlation 0.99 | 0.999 |
| 52 of 188 compounds toxic (union over three lines) | 53 of 188 |
| Triamcinolone forms a distinct A549 cluster, 95% pure | A cluster 93% triamcinolone; its cells neighbour each other 103x more often than chance |
| HDAC inhibitors give the most prominent response | 19 of the 20 most shifted compound-doses, rising steeply with dose |
| Trametinib sits near the HSP90 inhibitors | Two HSP90 inhibitors rank 4th and 5th most similar of 276 responding compound-doses |
| Bosutinib is toxic in K562 but not A549 | Minimum viability 0.18 in K562 against 0.97 in A549 |
| 6,238 dose-dependent genes across three lines | 7,714 by the authors' test; 973 respond in all three lines |

Four independent marker programmes also behave as the biology predicts: glucocorticoid targets rise with triamcinolone (FKBP5 +3.7 log2FC), ACLY and ACSS2 rise with HDAC inhibitors, ERK targets fall with trametinib (DUSP6 −3.6), and heat shock genes rise with HSP90 inhibitors. These use the pseudobulk counts only, so they do not depend on any embedding or clustering choice.

Two patterns emerged that the paper does not discuss. K562 has 29 compounds toxic in that line alone, led by the BCR-ABL inhibitors bosutinib, dasatinib and nilotinib, which matches the fusion oncogene that drives this leukaemia line. And the compound whose response most resembles trametinib is SL-327, another MEK inhibitor, followed by inhibitors of receptors upstream of MEK on the same pathway (lapatinib, pelitinib, crizotinib). A measure built to test one published claim recovered the signalling pathway on its own, which is reassuring about the measure.

### Three results that go beyond the paper

**1. Toxicity calls depend strongly on how plate effects are removed, and a pre-specified test picks the correction that reproduces the paper.**

Cells per well vary by plate for handling reasons, so plate effects have to be removed before viability can be compared. The authors estimate those effects with a log-link model, which is multiplicative, and then remove them by subtraction. Applied exactly as written, that formula calls 69 compounds toxic across the three lines and shifts calls between lines (A549 52 against 17, MCF7 12 against 17); it also pushes 76 A549 wells below zero, which then have to be floored.

Rather than assume either approach, the pipeline fits three corrections and selects between them by a rule fixed before the counts were seen: use the one under which the two replicates agree best. That rule picks a ratio correction, which gives 53 toxic compounds, matching the published 52. It also leaves vehicle wells less variable (CV 0.25 against 0.34) and floors no wells, and raw cell counts, which use no correction model at all, agree with it.

The honest reading is not that the paper is wrong; their published number matches the ratio result, so their released code may differ from what produced it. The finding is that this call is highly sensitive to a normalisation choice that is easy to overlook, and that an evidence-based choice recovers the right answer.

**2. Treating cells as independent overstates weak effects.**

Each well holds many cells, and they share that well's handling. A test that treats every cell as an independent observation can therefore read well-to-well variation as a dose effect. Repeating the analyses with wells as the unit of replication: the number of A549 compound-doses whose transcriptome shifts beyond vehicle falls from 616 to 280 of 752, and the dose-dependent gene union falls from 7,714 to 5,439. Strong responders keep most of their genes; many compounds with 10 to 50 significant genes at cell level keep none. The well-level test has less power (about 40 samples per compound), so this is best read as "not robust to well structure" rather than proof of false positives.

**3. Transcription reacts at lower doses than cell death, and the early warning is growth shutdown rather than a stress response.**

Judged against the same vehicle-well noise standard, 136 of 188 A549 compounds change transcription at some dose while 30 reduce cell numbers. Where both happen, transcription comes first for 13 compounds, at the same dose for 12, and later for 3. For AR-42 and CUDC-907 the transcriptome moves at 10 nM and cells die only at 10 µM.

That raises the practical question: at a dose where nothing looks wrong, does the transcriptome already know what is coming? Taking compounds that become toxic only at 10 µM and reading their profile at 1 µM (49 toxic against 311 non-toxic compound-line pairs, cross-validation grouped by compound):

- The cell count at 1 µM predicts best (AUROC 0.88); these compounds are already slightly reduced before they cross any threshold.
- Transcription alone reaches 0.81 (permutation p = 0.005), which matters where cells cannot be counted, but it adds nothing once the count is known.
- Restricting to compounds whose cell count at 1 µM is still normal, the overall transcriptional shift still warns (0.68 against 0.63 for the count, p < 0.001), though with 19 toxic compounds left, mostly K562, this is suggestive rather than settled.
- **The signal is not where toxicology usually looks.** The overall size of the transcriptional change and loss of proliferation genes predict toxicity; p53, apoptosis and oxidative stress do not. Heat shock, unfolded protein response and DNA repair scores are *lower* in compounds heading for toxicity, consistent with reduced biosynthesis in cells that have stopped growing.

This fits what viability means here: cells per well after 24 hours counts arrested division as well as death. The strongest p53 activators in A549 are antimetabolites (raltitrexed, 5-fluorouracil, carmofur) that halt cells without killing them within a day.

### Predicting a new compound's response from its structure

The last stage asks whether a compound's effect can be anticipated before testing it. All 188 names resolved to a structure through PubChem; these become Morgan fingerprints and seven physicochemical descriptors, used to predict both toxicity and the size of the transcriptional shift, with the cell line always included so that a cell-line-only model is the baseline (AUROC 0.52 for toxicity, r = −0.05 for the shift).

How compounds are held out turns out to matter more than which model is used, and it changes the conclusion.

| | Held out by compound | Held out by target class |
|---|---|---|
| Transcriptional shift (Pearson r) | 0.61 | **0.23** |
| Toxicity (AUROC) | 0.65 | **0.61** |

**Transcriptional magnitude looks highly predictable, but mostly because models recognise chemical families.** Making the holdout progressively stricter takes the signal apart. Fingerprints plus descriptors reach r = 0.61 when single compounds are held out, and barely move under scaffold holdout, which sounds like generalisation. It is not: the panel is chemically diverse, so 169 of 188 compounds have a scaffold of their own and that scheme is close to holding out one compound at a time. Grouping chemically similar compounds together does start to bite, and holding out a whole mechanism removes almost all of it.

| Held out by (clusters) | compound (188) | scaffold (169) | similar, strict (177) | similar, loose (121) | target class (67) |
|---|---|---|---|---|---|
| Shift, fingerprint + descriptors (r) | 0.61 | 0.58 | 0.58 | 0.51 | **0.22** |
| Shift, fingerprint alone (r) | 0.54 | 0.52 | 0.51 | 0.43 | **0.12** |
| Toxicity, descriptors (AUROC) | 0.64 | 0.63 | 0.65 | 0.65 | **0.61** |

Read along the top row: the more the training set is stripped of compounds resembling the test set, the less of the transcriptional signal survives. Most of the apparent predictive power was recognising that a compound belongs to a family already seen.

**Toxicity has a lower ceiling but generalises to mechanisms never seen.** The best model reaches only AUROC 0.65, yet physicochemical descriptors alone score 0.64 when compounds are held out and still 0.61 when an entire target class is held out, essentially no loss. The important descriptors are molecular weight, polar surface area and lipophilicity: larger, greasier molecules are more often cytotoxic, which is a long-standing rule of thumb in medicinal chemistry and does not depend on knowing the mechanism. Fingerprints add nothing here and slightly hurt.

So the two tasks fail in opposite ways. Predicting how much a compound perturbs the transcriptome works well within known chemistry and poorly outside it. Predicting whether a compound is cytotoxic works only modestly, but what it learns is a general physicochemical property that transfers to new mechanisms. For a screening programme, the second is the more useful kind of model even though its numbers look worse, and that distinction only becomes visible under the harder holdout.

---

## 📊 Figures

**Across cell lines.** Toxic compounds under each plate correction, per line and as the union the paper reports; dose-dependent genes per line, with cells or wells as samples.

![Cross-line summary](figures/cross_line.png)

**Embedding built with the authors' settings** (A549). Compound classes, HDAC inhibitors by dose, the triamcinolone, trametinib and HSP90 inhibitor neighbourhoods, proliferation index, clusters, and the most shifted compound-doses.

![Embedding](figures/A549_embedding.png)

**Known marker responses** by dose, as log2 fold change against vehicle.

![Markers](figures/A549_marker_check.png)

**Viability** at the top dose and dose-response curves for the most toxic compounds, with the plate correction chosen by replicate concordance.

![Viability](figures/A549_viability.png)

**Dose-dependent transcription.** Left: genes per compound with cells or wells as samples, same correction. Middle: viability by dose for the strongest transcriptional responders, with the vehicle-well floor. Right: lowest dose with a transcriptional shift against lowest cytotoxic dose.

![Dose response](figures/A549_dose_response.png)

**Stress programmes.** Share of compounds with each programme activated by dose, and each programme's correlation with viability.

![Stress programmes](figures/A549_stress_programmes.png)

**Early warning.** Predicting toxicity at 10 µM from the profile at 1 µM, for all compounds and for those whose cell count is still normal.

![Early warning](figures/early_warning.png)

**Prediction from structure.** Toxicity and transcriptional shift of held-out compounds, from holding out single compounds to holding out a whole target class.

![Prediction](figures/prediction.png)

The same per-line figures for K562 and MCF7 are in [`figures/`](figures/).

---

## 🧬 How the pipeline is put together

| Stage | What it does | Output |
|---|---|---|
| 1. Data and metadata | Downloads both pertpy versions of sci-Plex3, checks file integrity, reports cell metadata, gene set and whether the matrix holds raw counts | `results/00_inspect/` |
| 2a. Subset and cell QC | Extracts each cell line with harmonized metadata, computes per-cell QC metrics, looks up plate and well by barcode | `results/01_subset/`, `results/02_qc/` |
| 2b. Pseudobulk and viability | Sums counts per compound, dose and replicate and checks replicate agreement; counts cells per well and fits four-parameter dose-response curves | `results/03_pseudobulk/`, `results/04_viability/` |
| 2c. Checks against the paper | Embedding with the authors' settings, neighbourhood enrichment, known marker genes from pseudobulk | `results/05_embedding/` |
| 2d. Methods chosen on evidence | Three plate corrections compared and one selected by replicate concordance; each compound-dose's shift from vehicle measured without clustering, against vehicle wells | `results/04_viability/`, `results/05_embedding/` |
| 3. Dose-dependent genes and potency | Quasi-Poisson dose test per gene with cells as samples (the authors' test) and with wells as samples; lowest transcriptional dose against lowest cytotoxic dose | `results/06_dose_response/` |
| 3c. Across cell lines | Combines toxicity and dose-dependent genes as the paper reports them, as a union over lines, under each correction | `results/07_cross_line/` |
| 4. Stress programmes and early warning | Scores eight curated stress programmes against vehicle wells and relates them to viability; tests whether the profile one dose below the top predicts toxicity at the top dose | `results/08_stress/`, `results/09_early_warning/` |
| 5. Prediction from structure | Looks up structures from PubChem, builds fingerprints and descriptors, predicts toxicity and transcriptional shift for held-out compounds and held-out scaffolds | `results/10_prediction/` |

---

## 🚀 Reproduce it

The whole analysis runs from one command on a SLURM cluster. Software is installed automatically into per-rule conda environments and the data are downloaded from public sources, so nothing needs to be prepared by hand.

**Requirements:** a SLURM cluster with conda (Miniforge, Anaconda or a conda module) and internet access from the compute nodes.

1. Clone the repository.
   ```bash
   git clone https://github.com/d1stadeyemi/snakemake-sciplex-perturbation-modeling.git
   cd snakemake-sciplex-perturbation-modeling
   ```
2. Enter your cluster details (account, partition, QOS) in the two places marked `HPC SETTINGS`: the `#SBATCH` header of `run_pipeline.sh`, and `profiles/slurm/config.yaml`.
3. Submit.
   ```bash
   sbatch run_pipeline.sh
   ```

To check the setup first, the test configuration runs the same workflow on the small sci-Plex2 pilot dataset in minutes:

```bash
sbatch run_pipeline.sh --configfile config/config_test.yaml
```

Extra arguments pass straight to Snakemake, for example `--dry-run` to list the planned jobs. A stopped run resumes where it left off. Each rule lists the script it runs as an input, so editing a script reruns that step and everything downstream of it, and nothing else.

---

## 🔬 Methods

**Data.** pertpy offers two versions of the screen. `sciplex3_raw` holds the authors' processed object: raw counts for 581,777 cells from the 24 hour treatment over 58,347 human genes, with their cell cycle scores and proliferation index; this is used for analysis. `srivatsan_2020_sciplex3` (scPerturb, 799,317 cells) adds a 72 hour experiment, unlabeled cells and mouse genes, but records plate and well, so it is used only to look up plate and well by barcode. Every cell matched with consistent labels.

**Cell filtering.** As in the authors' code, no mitochondrial or UMI filter is applied (`qc.apply_filters: false`). The mitochondrial fraction here is a single broad peak near 20%, so the common fixed cut-off of 10% would discard most good cells. The QC report records what each optional filter would have removed.

**Viability.** Cells are counted per well. Plate effects are removed by three corrections: the authors' (Poisson model, subtracted), a ratio form of the same model, and per-plate median scaling. The one with the best replicate concordance (Lin's CCC over all compound-doses) is used and all three are reported. A four-parameter log-logistic curve is fitted per compound with vehicle wells at dose zero.

**Embedding.** As in the authors' code: genes detected in more than 5% of cells for some compound, log normalisation, 25 PCs with sequencing depth and replicate regressed out, cosine distance with 20 neighbours. A compound-dose's shift is its centroid distance from vehicle in that space, compared against every pairing of one vehicle well per replicate.

**Dose-dependent genes.** As in the authors' `test_drug_dependence`: per compound, its cells plus all vehicle cells, genes detected in more than 5% of either, a quasi-Poisson GLM per gene on log(dose + 0.01) with a size-factor offset, Holm correction over all tests. The same test is repeated with wells as samples. The fit is vectorised over genes and matches statsmodels coefficients and standard errors.

**Potency.** The lowest transcriptional dose is the lowest dose whose shift exceeds every vehicle-well pair. The lowest cytotoxic dose is the lowest dose whose cells per well, relative to vehicle, fall below every vehicle-well pair and below 0.75.

**Stress programmes.** Eight compact gene sets from the literature: p53 targets, unfolded protein response, integrated stress response, NRF2 oxidative stress, heat shock, DNA repair and replication (many members are also cell-cycle genes, so it partly tracks proliferation), apoptosis and proliferation. Each gene is standardised against vehicle wells and a programme's score is the mean over its expressed genes. A programme counts as activated when its score exceeds every vehicle-well pair in the expected direction.

**Early warning.** Compounds first cytotoxic at the top dose are compared with compounds that are never cytotoxic and keep viability of at least 0.75. Features come from one dose below the top: programme scores, transcriptional shift and viability. Logistic models are compared by AUROC under cross-validation grouped by compound, with label permutations within each line as the null. The analysis is repeated on compounds whose cell count at the feature dose is still normal (viability at least 0.9).

**Prediction from structure.** Compound names are resolved to SMILES through PubChem, trying the full name, the name without salt words, and each alias in brackets, keeping the largest fragment; unresolved names can be supplied in `config/curated_smiles.tsv`. Features are Morgan fingerprints (radius 2, 1024 bits, bits present in at least five rows) and seven descriptors, with cell line always included so that a cell-line-only model is the baseline. Logistic or ridge regression and random forests are compared under cross-validation grouped by compound, by Murcko scaffold, by Butina cluster of chemically similar compounds at two cutoffs, and by target class. Descriptor importances come from a random forest fitted on all rows.

---

## ⚠️ Limitations

- 10 nM is the lowest dose tested, so many compounds already respond at the floor; fold differences between transcriptional and cytotoxic doses are lower bounds.
- Part of the gap between transcription and cytotoxicity reflects measurement power: about 100 cells per well is a noisy viability readout, while hundreds of cells across thousands of genes is a sensitive transcriptional one.
- Single-dose calls can still be noise. Mocetinostat is called cytotoxic at 10 nM but keeps 0.88 viability at the top dose.
- The well-level test has about 40 samples per compound and less power than the cell-level test, so a gene missing at well level is not proof of a false positive.
- The early-warning positives are uneven across lines (K562 33, A549 12, MCF7 4), so K562 drives much of that result.
- The authors' published viability may come from a different version of their code than the one read here: their 52 matches a ratio correction, not the subtraction formula in `bin/dose_response.R` applied as written.
- The paper's 6,238 dose-dependent genes may have been corrected over all three lines together; Holm is applied per line here, which is less strict.
- The stress gene sets are compact curated lists rather than full Hallmark or Reactome collections.
- Scaffold holdout is weaker than it sounds on this panel: 169 of 188 compounds have their own Murcko scaffold, so it is close to holding out single compounds. Strict similarity clustering is much the same (177 clusters); the loose cutoff (121) and target class (67) are the schemes that actually test generalisation.
- Under target-class holdout the target-class feature is uninformative by construction, since the held-out class never appears in training; that cell of the table is not a finding.
- Toxicity in the prediction stage is "viability below 0.5 at any dose", so it inherits the sensitivity to plate correction described above.
- Cell counts from hashing measure recovered cells, which reflects viability but also capture and hash quality.

---

## 🗂️ Repository layout

```
config/            analysis settings (datasets, thresholds, gene sets, models)
profiles/slurm/    cluster settings for Snakemake
workflow/
  Snakefile        entry point
  rules/           one file per stage
  envs/            conda environment for each rule
  scripts/         Python scripts called by the rules
figures/           key figures, copied here by the pipeline
run_pipeline.sh    one-command SLURM launcher
```

`data/`, `results/` and `logs/` are created by the pipeline and are not tracked by git.

---

## 📚 Data and citation

Srivatsan SR, McFaline-Figueroa JL, Ramani V, et al., Trapnell C. Massively multiplex chemical transcriptomics at single-cell resolution. *Science* 367(6473):45-51 (2020). doi:10.1126/science.aax6234

Authors' code: [cole-trapnell-lab/sci-plex](https://github.com/cole-trapnell-lab/sci-plex). Raw data: GEO [GSE139944](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE139944). Processed `.h5ad` files: [pertpy](https://github.com/scverse/pertpy) data loaders, including the [scPerturb](https://projects.sanderlab.org/scperturb/) harmonized version. Compound structures: [PubChem](https://pubchem.ncbi.nlm.nih.gov/).

## License

MIT
