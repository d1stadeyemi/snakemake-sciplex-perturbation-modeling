#!/usr/bin/env python
"""Predict a compound's response from its chemical structure, for held-out compounds.

Two tasks per cell line, pooled into one table with the cell line as a feature:
  toxicity    (classification): viability < --toxic-threshold at any dose
  shift       (regression): log10 of the largest transcriptional shift over doses

Feature sets, each compared on the same folds:
  cell line only            the baseline any model must beat
  target class              the annotated target of the compound (one-hot)
  fingerprint               Morgan fingerprint of the structure (radius 2)
  descriptors               size, lipophilicity, polarity, rings, rotatable bonds
  fingerprint + descriptors
  structure + target class

Models: logistic or ridge regression, and a random forest.

Held-out compounds are grouped four ways, from easiest to hardest:
  by compound        a compound's three cell lines always share a fold
  by scaffold        whole Bemis-Murcko scaffolds (the ring core). In this panel
                     almost every compound has its own scaffold, so this is barely
                     harder than holding out by compound; it is reported for
                     completeness rather than as a test of generalisation
  by similarity      Butina clusters of chemically similar compounds, one holdout
                     per --tanimoto-cutoffs value; on a diverse panel even a loose
                     cutoff can leave mostly singletons, which this reports
  by target class    a whole mechanism is unseen in training, which asks whether a
                     response can be predicted for a mode of action never observed

"""
import argparse
import json

import matplotlib
import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestClassifier, RandomForestRegressor
from sklearn.linear_model import LogisticRegression, Ridge
from sklearn.metrics import roc_auc_score
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402


def featurise(smiles, n_bits=1024, radius=2):
    """Morgan fingerprint, physicochemical descriptors and Murcko scaffold per molecule."""
    from rdkit import Chem, RDLogger
    from rdkit.Chem import Descriptors
    from rdkit.Chem.rdFingerprintGenerator import GetMorganGenerator
    from rdkit.Chem.Scaffolds import MurckoScaffold
    RDLogger.DisableLog("rdApp.*")
    gen = GetMorganGenerator(radius=radius, fpSize=n_bits)
    fps, desc, scaf, ok = [], [], [], []
    for s in smiles:
        m = Chem.MolFromSmiles(s) if isinstance(s, str) and s else None
        if m is None:
            fps.append(np.zeros(n_bits)); desc.append([np.nan] * 7); scaf.append(""); ok.append(False)
            continue
        fps.append(np.asarray(gen.GetFingerprintAsNumPy(m), dtype=float))
        desc.append([Descriptors.MolWt(m), Descriptors.MolLogP(m), Descriptors.TPSA(m),
                     Descriptors.NumHDonors(m), Descriptors.NumHAcceptors(m),
                     Descriptors.NumRotatableBonds(m), Descriptors.RingCount(m)])
        try:
            scaf.append(MurckoScaffold.MurckoScaffoldSmiles(mol=m) or s)
        except Exception:
            scaf.append(s)
        ok.append(True)
    cols = ["mol_weight", "logp", "tpsa", "h_donors", "h_acceptors", "rotatable_bonds", "rings"]
    return np.vstack(fps), pd.DataFrame(desc, columns=cols), np.array(scaf), np.array(ok)


def similarity_clusters(fp, cutoff=0.4):
    """Butina clusters of Tanimoto distance; analogues land in the same cluster."""
    from rdkit import DataStructs
    from rdkit.Chem import rdMolDescriptors  # noqa: F401  (ensures RDKit is importable)
    from rdkit.ML.Cluster import Butina
    bv = []
    for row in fp:
        b = DataStructs.ExplicitBitVect(len(row))
        b.SetBitsFromList([int(i) for i in np.flatnonzero(row)])
        bv.append(b)
    dists = []
    for i in range(1, len(bv)):
        dists.extend(1 - np.asarray(DataStructs.BulkTanimotoSimilarity(bv[i], bv[:i])))
    clusters = Butina.ClusterData(dists, len(bv), cutoff, isDistData=True)
    out = np.empty(len(bv), dtype=object)
    for k, members in enumerate(clusters):
        for m in members:
            out[m] = f"cluster{k}"
    return out


def grouped_cv(X, y, groups, model_fn, task, n_repeats, seed, n_splits=5):
    rng = np.random.default_rng(seed)
    ug = np.unique(groups)
    k = min(n_splits, len(ug))
    out = []
    for _ in range(n_repeats):
        fold_of = dict(zip(ug, rng.permutation(np.arange(len(ug)) % k)))
        f = np.array([fold_of[g] for g in groups])
        pred = np.full(len(y), np.nan)
        for i in range(k):
            tr, te = f != i, f == i
            if te.sum() == 0 or (task == "toxicity" and len(np.unique(y[tr])) < 2):
                continue
            m = model_fn()
            m.fit(X[tr], y[tr])
            pred[te] = m.predict_proba(X[te])[:, 1] if task == "toxicity" else m.predict(X[te])
        v = ~np.isnan(pred)
        if task == "toxicity":
            if len(np.unique(y[v])) == 2:
                out.append(roc_auc_score(y[v], pred[v]))
        elif v.sum() > 2:
            out.append(float(np.corrcoef(y[v], pred[v])[0, 1]))
    return np.array(out)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--scores", nargs="+", required=True, help="programme_scores.tsv per cell line")
    ap.add_argument("--smiles", required=True)
    ap.add_argument("--toxic-threshold", type=float, default=0.5)
    ap.add_argument("--n-bits", type=int, default=1024)
    ap.add_argument("--tanimoto-cutoffs", type=float, nargs="+", default=[0.4, 0.7],
                    help="Butina distance cutoffs; one similarity holdout per value (larger groups more compounds)")
    ap.add_argument("--n-repeats", type=int, default=10)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--out-table", required=True)
    ap.add_argument("--out-plot", required=True)
    ap.add_argument("--out-report", required=True)
    ap.add_argument("--out-json", required=True)
    args = ap.parse_args()

    d = pd.concat([pd.read_csv(f, sep="\t") for f in args.scores], ignore_index=True)
    d["compound"] = d["compound"].astype(str)
    agg = (d.groupby(["cell_line", "compound"])
           .agg(min_viability=("viability", "min"), max_shift=("shift", "max"),
                target=("target", "first")).reset_index())
    agg["toxicity"] = (agg.min_viability < args.toxic_threshold).astype(int)
    agg["shift"] = np.log10(agg.max_shift.clip(lower=0.1))

    smi = pd.read_csv(args.smiles, sep="\t").fillna("")
    agg = agg.merge(smi[["compound", "smiles"]], on="compound", how="left")
    fp, desc, scaf, ok = featurise(agg.smiles.fillna("").tolist(), n_bits=args.n_bits)
    agg["scaffold"] = scaf
    agg["has_structure"] = ok
    agg.to_csv(args.out_table, sep="\t", index=False)
    sel = ok & agg.max_shift.notna().to_numpy()
    use = agg[sel].reset_index(drop=True)
    fp, desc = fp[sel], desc[sel].reset_index(drop=True)
    keep_bits = fp.sum(axis=0) >= 5 if len(fp) else np.zeros(fp.shape[1], bool)   # bits seen in at least 5 rows
    fp = fp[:, keep_bits]

    info = {"rows": int(len(use)), "compounds": int(use.compound.nunique()),
            "compounds_with_structure": int(smi.smiles.astype(bool).sum()), "compounds_total": int(len(smi)),
            "scaffolds": int(pd.Series(use.scaffold).nunique()), "fingerprint_bits_used": int(keep_bits.sum()),
            "toxic_rows": int(use.toxicity.sum()), "results": []}
    with open(args.out_json, "w") as fh:
        json.dump(info, fh, indent=1, default=str)
    if len(use) < 10:
        msg = ("# Predicting responses of held-out compounds from chemical structure\n\n"
               f"Only {info['compounds_with_structure']} of {info['compounds_total']} compounds resolved to a "
               "structure, so no model was fitted. See `smiles_report.md`: either the compute nodes could not reach "
               "PubChem, or those names need entries in the curated file named by `prediction.curated_smiles`.\n")
        fig, ax = plt.subplots(figsize=(8, 3))
        ax.text(0.5, 0.5, "no structures resolved:\nsee smiles_report.md", ha="center", va="center")
        ax.axis("off")
        fig.savefig(args.out_plot, dpi=120); plt.close(fig)
        with open(args.out_report, "w") as fh:
            fh.write(msg)
        print(msg)
        return

    L = pd.get_dummies(use.cell_line, drop_first=True, dtype=float).to_numpy()
    tgt = use.target.fillna("unknown").astype(str).str.split(",").str[0].str.strip()
    counts = tgt.value_counts()
    T = pd.get_dummies(tgt.where(tgt.map(counts) >= 3, "other"), dtype=float).to_numpy()
    D = desc.fillna(desc.median()).to_numpy()
    sets = {"cell line only": L, "target class": np.hstack([L, T]), "fingerprint": np.hstack([L, fp]),
            "descriptors": np.hstack([L, D]), "fingerprint + descriptors": np.hstack([L, fp, D]),
            "structure + target class": np.hstack([L, fp, D, T])}
    models = {"linear": {"toxicity": lambda: make_pipeline(StandardScaler(with_mean=False),
                                                           LogisticRegression(C=0.1, class_weight="balanced", max_iter=3000)),
                         "shift": lambda: make_pipeline(StandardScaler(with_mean=False), Ridge(alpha=10.0))},
              "random forest": {"toxicity": lambda: RandomForestClassifier(n_estimators=400, min_samples_leaf=3,
                                                                           class_weight="balanced", random_state=0, n_jobs=-1),
                                "shift": lambda: RandomForestRegressor(n_estimators=400, min_samples_leaf=3,
                                                                       random_state=0, n_jobs=-1)}}
    groupings = {"compound": use.compound.to_numpy(), "scaffold": use.scaffold.to_numpy()}
    info["similarity_clusters"] = {}
    for cut in args.tanimoto_cutoffs:
        cl_ = similarity_clusters(fp, cut)
        use[f"similarity_cluster_{cut:g}"] = cl_
        groupings[f"similarity {cut:g}"] = cl_
        info["similarity_clusters"][f"{cut:g}"] = int(pd.Series(cl_).nunique())
    groupings["target class"] = tgt.to_numpy()
    info["target_classes"] = int(tgt.nunique())

    rows = []
    for task, metric in [("toxicity", "AUROC"), ("shift", "Pearson r")]:
        y = use[task].to_numpy(float)
        if task == "toxicity" and (y.sum() < 5 or (1 - y).sum() < 5):
            continue
        for gname, g in groupings.items():
            for fname, X in sets.items():
                for mname, fns in models.items():
                    if fname == "cell line only" and mname == "random forest":
                        continue
                    s = grouped_cv(X, y, g, fns[task], task, args.n_repeats, args.seed)
                    if len(s):
                        rows.append({"task": task, "metric": metric, "held out by": gname, "features": fname,
                                     "model": mname, "score": round(float(s.mean()), 3), "sd": round(float(s.std()), 3)})
    res = pd.DataFrame(rows, columns=["task", "metric", "held out by", "features", "model", "score", "sd"])

    imp = {}
    for task in ["toxicity", "shift"]:
        if task == "toxicity" and (use.toxicity.sum() < 5 or (1 - use.toxicity).sum() < 5):
            continue
        m = models["random forest"][task]()
        m.fit(np.hstack([L, D]), use[task].to_numpy(float))
        names = [f"cell_line_{i}" for i in range(L.shape[1])] + list(desc.columns)
        imp[task] = dict(sorted(zip(names, m.feature_importances_.round(3)), key=lambda kv: -kv[1]))
    info["descriptor_importance"] = imp
    info["results"] = res.to_dict(orient="records")
    with open(args.out_json, "w") as fh:
        json.dump(info, fh, indent=1, default=str)

    fig, ax = plt.subplots(1, 2, figsize=(15, 5.5))
    order = ["compound", "scaffold"] + [f"similarity {c:g}" for c in args.tanimoto_cutoffs] + ["target class"]
    for k, (task, lim, ref) in enumerate([("toxicity", (0.3, 1.0), 0.5), ("shift", (-0.2, 1.0), 0.0)]):
        t = res[res.task == task]
        if not len(t):
            ax[k].axis("off"); continue
        best = (t.sort_values("model", key=lambda c: c.ne("random forest"))
                .drop_duplicates(["features", "held out by"]))
        piv = best.pivot_table(index="features", columns="held out by", values="score")
        piv = piv.reindex(index=[f for f in sets if f in piv.index],
                          columns=[g for g in order if g in piv.columns])
        pos = np.arange(len(piv))
        w = 0.8 / max(piv.shape[1], 1)
        for j, col in enumerate(piv.columns):
            ax[k].barh(pos + j * w, piv[col].to_numpy(), w, label=col)
        ax[k].set_yticks(pos + w * (piv.shape[1] - 1) / 2, piv.index)
        ax[k].axvline(ref, c="grey", ls="--")
        ax[k].set(xlim=lim, xlabel=t.metric.iloc[0],
                  title=f"Predicting {task} of held-out compounds\n(best model per cell)")
        ax[k].legend(fontsize=7, title="held out by")
    fig.tight_layout(); fig.savefig(args.out_plot, dpi=120); plt.close(fig)

    R = ["# Predicting responses of held-out compounds from chemical structure", "",
         f"{info['compounds_with_structure']} of {info['compounds_total']} compounds resolved to a structure; "
         f"{info['rows']} compound x cell line rows from {info['compounds']} compounds over "
         f"{info['scaffolds']} distinct scaffolds, "
         + ", ".join(f"{v} clusters at Tanimoto distance {k}" for k, v in info["similarity_clusters"].items())
         + f" and "
         f"{info['target_classes']} target classes; {info['fingerprint_bits_used']} fingerprint bits used.", "",
         "Toxicity means viability below "
         f"{args.toxic_threshold:g} at any dose ({info['toxic_rows']} of {info['rows']} rows). Shift is log10 of the "
         "largest transcriptional shift over doses. Cell line is a feature in every model, so 'cell line only' is the "
         "baseline to beat.", "",
         "Holdout schemes, from easiest to hardest. By compound keeps a compound's cell lines together. "
         f"By scaffold holds out whole ring cores, but with {info['scaffolds']} scaffolds for {info['compounds']} "
         "compounds nearly every compound has its own, so it is barely harder than by compound. By similarity holds "
         "out Butina clusters of chemically similar compounds, at each cutoff listed above; a larger distance cutoff "
         "groups more compounds together, and where the panel is chemically diverse even a loose cutoff leaves mostly "
         "singletons, in which case this scheme is no harder than holding out single compounds. By target class leaves "
         "a whole mechanism unseen in training, which asks whether the response of a mode of action never observed can "
         "be predicted. Note that the target-class feature row under target-class holdout is uninformative by "
         "construction: the held-out class never appears in training.", ""]
    for task in ["toxicity", "shift"]:
        t = res[res.task == task]
        if not len(t):
            continue
        R += [f"## {task.capitalize()} ({t.metric.iloc[0]})", "",
              t.pivot_table(index="features", columns=["held out by", "model"], values="score")
              .reindex(index=[f for f in sets if f in t.features.values])
              .reindex(columns=[g for g in order if g in t["held out by"].values], level=0).to_markdown(), ""]
        if task in info.get("descriptor_importance", {}):
            top = list(info["descriptor_importance"][task].items())[:5]
            R += ["Most important descriptors (random forest, all rows): "
                  + ", ".join(f"{k} {v}" for k, v in top if not k.startswith("cell_line_")), ""]
    with open(args.out_report, "w") as fh:
        fh.write("\n".join(R) + "\n")
    print("\n".join(R))


if __name__ == "__main__":
    main()
