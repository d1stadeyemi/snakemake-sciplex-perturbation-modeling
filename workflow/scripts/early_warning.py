#!/usr/bin/env python
"""Early warning: does transcription below the toxic dose predict toxicity?

Per cell line, compounds are labelled from the potency step:
  positive: cytotoxic first at the top dose (lowest cytotoxic dose = top dose);
  negative: never cytotoxic, viability >= --nontoxic-min at every dose;
  everything else (cytotoxic at a lower dose, or ambiguous) is left out.
Features come from the dose one step below the top, where positives are not yet
cytotoxic by definition: stress-programme scores, transcriptional shift and
viability at that dose.

Models (logistic regression, L2, balanced classes; cell line always included):
line only, viability, shift, programmes, programmes + viability, all features.
Cross-validation is grouped by compound, so a compound's cell lines are always in
the same fold, repeated over shuffled fold assignments. AUROC is pooled over the
out-of-fold predictions of each repeat. Label permutations within each cell line
give the null for the programme-based models. Each programme is also scored on
its own in its expected direction (no fitting), with a permutation p-value.
"""
import argparse
import json

import matplotlib
import numpy as np
import pandas as pd
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402


def cv_auc(X, y, groups, n_repeats, seed, n_splits=5):
    rng = np.random.default_rng(seed)
    ug = np.unique(groups)
    k = min(n_splits, len(ug))
    aucs = []
    for _ in range(n_repeats):
        fold_of = dict(zip(ug, rng.permutation(np.arange(len(ug)) % k)))
        f = np.array([fold_of[g] for g in groups])
        pred = np.full(len(y), np.nan)
        for i in range(k):
            tr, te = f != i, f == i
            if te.sum() == 0 or len(np.unique(y[tr])) < 2:
                continue
            m = make_pipeline(SimpleImputer(strategy="median"), StandardScaler(),
                              LogisticRegression(C=1.0, class_weight="balanced", max_iter=2000))
            m.fit(X[tr], y[tr])
            pred[te] = m.predict_proba(X[te])[:, 1]
        ok = ~np.isnan(pred)
        if len(np.unique(y[ok])) == 2:
            aucs.append(roc_auc_score(y[ok], pred[ok]))
    return np.array(aucs)


def permute_within(y, strata, rng):
    yp = y.copy()
    for s in np.unique(strata):
        i = np.flatnonzero(strata == s)
        yp[i] = rng.permutation(y[i])
    return yp


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--scores", nargs="+", required=True, help="programme_scores.tsv per cell line")
    ap.add_argument("--summaries", nargs="+", required=True, help="compound_summary.tsv per cell line, same order")
    ap.add_argument("--nontoxic-min", type=float, default=0.75)
    ap.add_argument("--n-repeats", type=int, default=20)
    ap.add_argument("--n-perm", type=int, default=200)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--out-table", required=True)
    ap.add_argument("--out-plot", required=True)
    ap.add_argument("--out-report", required=True)
    ap.add_argument("--out-json", required=True)
    args = ap.parse_args()

    rows, design = [], {}
    for fs, fsum in zip(args.scores, args.summaries):
        sc = pd.read_csv(fs, sep="\t")
        sm = pd.read_csv(fsum, sep="\t")
        cl = str(sc.cell_line.iloc[0])
        doses = sorted(sc.dose_nM.unique())
        if len(doses) < 2:
            continue
        top, feat = doses[-1], doses[-2]
        vcols = [c for c in sm.columns if c.startswith("viability_") and c.endswith("nM") and c[10:-2].isdigit()]
        sm["min_viability"] = sm[vcols].min(axis=1)
        pos = sm.lowest_cytotoxic_dose_nM == top
        neg = sm.lowest_cytotoxic_dose_nM.isna() & (sm.min_viability >= args.nontoxic_min)
        lab = pd.concat([sm.loc[pos, ["compound"]].assign(toxic=1), sm.loc[neg, ["compound"]].assign(toxic=0)])
        f = sc[sc.dose_nM == feat].merge(lab, on="compound")
        rows.append(f)
        design[cl] = {"top_dose_nM": top, "feature_dose_nM": feat, "positives": int(pos.sum()),
                      "negatives": int(neg.sum()), "left_out": int(len(sm) - pos.sum() - neg.sum())}
    d = pd.concat(rows, ignore_index=True)
    progs = [c[:-8] for c in d.columns if c.endswith("__active")]
    progs = [p for p in progs if d[p].notna().any()]
    d.to_csv(args.out_table, sep="\t", index=False)
    y = d.toxic.to_numpy()
    groups = d.compound.to_numpy()
    lines = d.cell_line.to_numpy()
    L = pd.get_dummies(d.cell_line, drop_first=True, dtype=float)
    info = {"design": design, "rows": int(len(d)), "positives": int(y.sum()), "negatives": int((1 - y).sum()),
            "compounds": int(d.compound.nunique()), "programmes": progs}

    def feats(cols):
        return pd.concat([L, d[cols]], axis=1).to_numpy(float) if cols else L.to_numpy(float)

    models = {"cell line only": [], "viability at feature dose": ["viability"], "transcriptional shift": ["shift"],
              "stress programmes": progs, "programmes + viability": progs + ["viability"],
              "all features": progs + ["viability", "shift"]}
    res, perm = {}, {}
    enough = y.sum() >= 5 and (1 - y).sum() >= 5
    if enough:
        for name, cols in models.items():
            if L.shape[1] == 0 and not cols:
                continue
            a = cv_auc(feats(cols) if (cols or L.shape[1]) else np.zeros((len(y), 1)), y, groups, args.n_repeats, args.seed)
            res[name] = {"auroc_mean": round(float(a.mean()), 3), "auroc_sd": round(float(a.std()), 3)}
        rng = np.random.default_rng(args.seed)
        for name in ["stress programmes", "programmes + viability"]:
            obs = res[name]["auroc_mean"]
            null = []
            for _ in range(args.n_perm):
                yp = permute_within(y, lines, rng)
                a = cv_auc(feats(models[name]), yp, groups, 1, int(rng.integers(1e9)))
                if len(a):
                    null.append(a[0])
            null = np.array(null)
            perm[name] = {"null_mean": round(float(null.mean()), 3),
                          "p": round((1 + int((null >= obs).sum())) / (len(null) + 1), 4)}
        # univariate, expected direction, no fitting
        uni = {}
        rng = np.random.default_rng(args.seed + 1)
        for p in progs + ["shift"]:
            v = d[p].to_numpy(float)
            sign = -1.0 if p == "proliferation" else 1.0
            ok = ~np.isnan(v)
            obs = roc_auc_score(y[ok], sign * v[ok])
            null = np.array([roc_auc_score(yy, sign * v[ok]) for yy in
                             (permute_within(y[ok], lines[ok], rng) for _ in range(2000))])
            uni[p] = {"auroc": round(float(obs), 3), "p": (1 + int((null >= obs).sum())) / 2001}
        vv = d.viability.to_numpy(float); ok = ~np.isnan(vv)
        uni["viability (lower = toxic)"] = {"auroc": round(float(roc_auc_score(y[ok], -vv[ok])), 3), "p": None}
        # standardised coefficients of the programme model on all data
        m = make_pipeline(SimpleImputer(strategy="median"), StandardScaler(),
                          LogisticRegression(C=1.0, class_weight="balanced", max_iter=2000))
        m.fit(feats(progs), y)
        coefs = dict(zip(list(L.columns) + progs, m[-1].coef_[0].round(3)))
        info.update(models=res, permutation=perm, univariate=uni, programme_coefficients=coefs)
    with open(args.out_json, "w") as fh:
        json.dump(info, fh, indent=1, default=str)

    fig, ax = plt.subplots(1, 2, figsize=(15, 5))
    if enough:
        names = list(res)
        ax[0].barh(names, [res[n]["auroc_mean"] for n in names], xerr=[res[n]["auroc_sd"] for n in names], color="#4c72b0")
        ax[0].axvline(0.5, c="grey", ls="--")
        ax[0].set(xlim=(0.3, 1), xlabel="cross-validated AUROC (grouped by compound)",
                  title="Predicting toxicity at the top dose from one dose below")
        u = pd.Series({k: v["auroc"] for k, v in uni.items()}).sort_values()
        ax[1].barh(u.index, u.to_numpy(), color=["#c44e52" if k.startswith("viability") else "#55a868" for k in u.index])
        ax[1].axvline(0.5, c="grey", ls="--")
        ax[1].set(xlim=(0.3, 1), xlabel="AUROC, single feature in its expected direction", title="Which signals warn early")
    fig.tight_layout(); fig.savefig(args.out_plot, dpi=120); plt.close(fig)

    R = ["# Early warning: transcription below the toxic dose", "",
         "Positives: compounds first cytotoxic at the top dose. Negatives: never cytotoxic, viability >= "
         f"{args.nontoxic_min:g} at every dose. Features from the dose one step below the top.", "",
         "| cell line | feature dose (nM) | top dose (nM) | positives | negatives | left out |", "|---|---|---|---|---|---|"]
    for cl, v in design.items():
        R.append(f"| {cl} | {v['feature_dose_nM']:g} | {v['top_dose_nM']:g} | {v['positives']} | {v['negatives']} | {v['left_out']} |")
    R += ["", f"{info['rows']} compound x line rows from {info['compounds']} compounds "
          f"({info['positives']} positive, {info['negatives']} negative).", ""]
    if not enough:
        R.append("Fewer than 5 positives or negatives: models not fitted.")
    else:
        R += ["## Cross-validated models", "",
              f"Grouped by compound, {args.n_repeats} repeats; cell line included in every model.", "",
              "| model | AUROC (mean ± sd) | permutation null mean | p |", "|---|---|---|---|"]
        for n, v in res.items():
            pv = perm.get(n, {})
            R.append(f"| {n} | {v['auroc_mean']} ± {v['auroc_sd']} | {pv.get('null_mean', '')} | {pv.get('p', '')} |")
        R += ["", "## Single signals (no fitting, expected direction)", "", "| signal | AUROC | permutation p |", "|---|---|---|"]
        for k, v in sorted(uni.items(), key=lambda kv: -kv[1]["auroc"]):
            R.append(f"| {k} | {v['auroc']} | {'' if v['p'] is None else round(v['p'], 4)} |")
        R += ["", "Standardised coefficients, programme model fitted on all rows: "
              + ", ".join(f"{k} {v}" for k, v in coefs.items() if k in progs)]
    with open(args.out_report, "w") as fh:
        fh.write("\n".join(R) + "\n")
    print("\n".join(R))


if __name__ == "__main__":
    main()
