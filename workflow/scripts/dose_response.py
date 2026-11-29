#!/usr/bin/env python
"""Dose-dependent genes per compound, at cell level (authors' test) and well level.

Cell level, as in test_drug_dependence() (cole-trapnell-lab/sci-plex,
Notebook10_DEG_analysis.R): for each compound, its cells plus all vehicle cells;
genes detected in more than 5% of treated or of vehicle cells; quasi-Poisson GLM
per gene, counts ~ log(dose_nM * treated + 0.01) with a size-factor offset and
no other terms; Holm correction over every test of the dose term (all compounds
and genes together), as their p.adjust() default does. BH is reported as well.

Every cell counts as an independent observation there, but cells from one well
share that well's handling, so the test can mistake well-to-well differences for
dose effects (pseudoreplication). The well-level test repeats it with wells as
samples: counts summed per well, the same genes, quasi-Poisson on
log(dose_nM + 0.01) + replicate with a library-size offset.

Transcriptional potency: for each compound and dose, distance of the two-well
mean profile (log2 CPM, genes with mean CPM >= 10 in vehicle wells) from the
vehicle mean, against a null of one vehicle well per replicate vs the remaining
vehicle wells. The lowest dose beyond the null maximum is the lowest effective
transcriptional dose, compared with the lowest dose at which viability falls
to the given level.
"""
import argparse
import itertools
import json

import anndata
import matplotlib
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy import stats

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402


def holm(p):
    p = np.asarray(p, float); n = len(p)
    if n == 0:
        return p
    order = np.argsort(p)
    adj = np.minimum(1, np.maximum.accumulate((n - np.arange(n)) * p[order]))
    out = np.empty(n); out[order] = adj
    return out


def bh(p):
    p = np.asarray(p, float); n = len(p)
    if n == 0:
        return p
    order = np.argsort(p)
    adj = np.minimum.accumulate((p[order] * n / np.arange(1, n + 1))[::-1])[::-1]
    out = np.empty(n); out[order] = np.minimum(adj, 1)
    return out


def quasi_poisson(Y, X, offset, term=1, max_iter=30, tol=1e-6):
    """Quasi-Poisson GLM fitted to every column of Y at once (IRLS, log link).
    Returns coefficient, standard error, t statistic and two-sided p for column `term` of X."""
    n, G = Y.shape
    p = X.shape[1]
    lib = np.exp(offset)
    beta = np.zeros((G, p))
    beta[:, 0] = np.log((Y.sum(axis=0) + 0.1) / lib.sum())
    converged = np.zeros(G, bool)
    for _ in range(max_iter):
        eta = np.clip(X @ beta.T + offset[:, None], -30, 30)
        mu = np.exp(eta)
        z = eta - offset[:, None] + (Y - mu) / mu
        XtWX = np.einsum("ip,iq,ig->gpq", X, X, mu) + 1e-8 * np.eye(p)
        XtWz = np.einsum("ip,ig->gp", X, mu * z)
        new = np.linalg.solve(XtWX, XtWz[..., None])[..., 0]
        step = np.abs(new - beta).max(axis=1)
        beta = new
        converged = step < tol
        if converged.all():
            break
    mu = np.exp(np.clip(X @ beta.T + offset[:, None], -30, 30))
    df = max(n - p, 1)
    phi = ((Y - mu) ** 2 / mu).sum(axis=0) / df
    XtWX = np.einsum("ip,iq,ig->gpq", X, X, mu) + 1e-8 * np.eye(p)
    cov = np.linalg.inv(XtWX)
    se = np.sqrt(np.maximum(phi * cov[:, term, term], 1e-300))
    t = beta[:, term] / se
    pval = 2 * stats.t.sf(np.abs(t), df)
    ok = converged & np.isfinite(t)
    pval = np.where(ok, pval, 1.0)
    return beta[:, term], se, t, pval, ok


def det_frac(M):
    return np.asarray((M > 0).sum(axis=0)).ravel() / max(M.shape[0], 1)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--h5ad", required=True, help="cells_qc.h5ad (all cells kept when QC filters are off)")
    ap.add_argument("--plate-map", default="")
    ap.add_argument("--viability-doses", required=True, help="viability_by_dose.tsv")
    ap.add_argument("--viability-fits", required=True, help="dose_response_fits.tsv")
    ap.add_argument("--min-frac", type=float, default=0.05)
    ap.add_argument("--pseudodose", type=float, default=0.01)
    ap.add_argument("--alpha", type=float, default=0.05)
    ap.add_argument("--viability-level", type=float, default=0.75,
                    help="viability below this marks the lowest cytotoxic dose")
    ap.add_argument("--gene-chunk", type=int, default=1500)
    ap.add_argument("--out-cell", required=True)
    ap.add_argument("--out-well", required=True)
    ap.add_argument("--out-summary", required=True)
    ap.add_argument("--out-plot", required=True)
    ap.add_argument("--out-report", required=True)
    ap.add_argument("--out-json", required=True)
    args = ap.parse_args()

    a = anndata.read_h5ad(args.h5ad)
    if "pass_qc" in a.obs.columns:
        a = a[a.obs["pass_qc"].astype(bool)].copy()
    cl = str(a.obs["cell_line"].iloc[0])
    X = sp.csr_matrix(a.X, dtype=np.float32)
    genes = np.asarray(a.var_names.astype(str))
    obs = a.obs.copy()
    obs["compound"] = obs["compound"].astype(str)
    obs["replicate"] = obs["replicate"].astype(str)
    n_umi = np.asarray(X.sum(axis=1)).ravel()
    if "size_factor" in obs.columns and obs["size_factor"].notna().all():
        sf = obs["size_factor"].to_numpy(float)
    else:
        sf = n_umi / np.exp(np.mean(np.log(np.maximum(n_umi, 1))))
    if args.plate_map:
        pm = pd.read_parquet(args.plate_map).set_index("analysis_index")
        obs = obs.join(pm[["plate", "well"]], how="left")
    if "well" not in obs.columns or obs["well"].isna().all():
        obs["well"] = obs["condition"].astype(str) + "_" + obs["replicate"]
    obs["well"] = obs["well"].astype(str)
    veh = obs["is_vehicle"].astype(bool).to_numpy()
    veh_idx = np.flatnonzero(veh)
    veh_frac = det_frac(X[veh_idx])

    # ---- well pseudobulk (all genes, sparse)
    wkeys = obs[["compound", "dose_nM", "replicate", "well", "is_vehicle"]].astype({"dose_nM": float})
    wkeys["is_vehicle"] = wkeys["is_vehicle"].astype(bool)
    wcode = wkeys.groupby(list(wkeys.columns), sort=False, observed=True).ngroup().to_numpy()
    nw = int(wcode.max()) + 1
    W = sp.csr_matrix((np.ones(len(wcode)), (wcode, np.arange(len(wcode)))), shape=(nw, len(wcode)))
    WB = (W @ X).tocsr()
    wells = wkeys.assign(code=wcode).drop_duplicates("code").sort_values("code").drop(columns="code").reset_index(drop=True)
    wells["n_cells"] = np.bincount(wcode)
    wells["lib"] = np.asarray(WB.sum(axis=1)).ravel()
    wells["is_vehicle"] = wells["is_vehicle"].astype(bool)
    vw = np.flatnonzero(wells.is_vehicle.to_numpy())

    compounds = sorted(obs.loc[~veh, "compound"].unique())
    cell_tabs, well_tabs = [], []
    for comp in compounds:
        tr_idx = np.flatnonzero((obs["compound"] == comp).to_numpy() & ~veh)
        keep = (det_frac(X[tr_idx]) > args.min_frac) | (veh_frac > args.min_frac)
        gi = np.flatnonzero(keep)
        idx = np.concatenate([tr_idx, veh_idx])
        dose = np.where(veh[idx], 0.0, obs["dose_nM"].to_numpy(float)[idx])
        Xd = np.column_stack([np.ones(len(idx)), np.log(dose + args.pseudodose)])
        off = np.log(sf[idx])
        rows = X[idx][:, gi].toarray()
        for s in range(0, len(gi), args.gene_chunk):
            sl = slice(s, s + args.gene_chunk)
            b, se, t, pv, ok = quasi_poisson(rows[:, sl].astype(float), Xd, off)
            cell_tabs.append(pd.DataFrame({"compound": comp, "gene": genes[gi[sl]], "coef": b, "se": se,
                                           "p": pv, "converged": ok}))
        # well level: this compound's wells + every vehicle well
        cw = np.flatnonzero((wells.compound == comp).to_numpy() & ~wells.is_vehicle.to_numpy())
        widx = np.concatenate([cw, vw])
        wd = np.where(wells.is_vehicle.to_numpy()[widx], 0.0, wells.dose_nM.to_numpy()[widx])
        reps = pd.get_dummies(wells.replicate.to_numpy()[widx], drop_first=True, dtype=float).to_numpy()
        Xw = np.column_stack([np.ones(len(widx)), np.log(wd + args.pseudodose), reps])
        Yw = WB[widx][:, gi].toarray().astype(float)
        offw = np.log(wells.lib.to_numpy()[widx] / np.median(wells.lib))
        b, se, t, pv, ok = quasi_poisson(Yw, Xw, offw)
        well_tabs.append(pd.DataFrame({"compound": comp, "gene": genes[gi], "coef": b, "se": se, "p": pv,
                                       "converged": ok, "n_wells": len(cw)}))
        print(f"{comp}: {len(tr_idx)} cells, {len(cw)} wells, {len(gi)} genes", flush=True)

    cell = pd.concat(cell_tabs, ignore_index=True)
    well = pd.concat(well_tabs, ignore_index=True)
    for t in (cell, well):
        t["q_holm"] = holm(t.p.to_numpy())                     # over all tests of the dose term
        t["q_bh"] = bh(t.p.to_numpy())
    cell.to_parquet(args.out_cell, index=False)
    well.to_parquet(args.out_well, index=False)

    # ---- transcriptional potency from well profiles
    cpm = WB.multiply(1e6 / np.maximum(wells.lib.to_numpy(), 1)[:, None]).tocsr()
    expr = np.asarray(cpm[vw].mean(axis=0)).ravel() >= 10
    L = np.log2(cpm[:, expr].toarray() + 1)
    vrep = wells.replicate.to_numpy()[vw]
    reps_u = sorted(set(vrep))
    if len(reps_u) >= 2:
        pairs = list(itertools.product(*[vw[vrep == r] for r in reps_u[:2]]))
    else:
        pairs = [(w,) for w in vw]
    null = []
    for pr in pairs:
        rest = np.setdiff1d(vw, pr)
        null.append(np.linalg.norm(L[list(pr)].mean(axis=0) - L[rest].mean(axis=0)))
    null = np.array(null)
    thr = float(null.max())
    vmean = L[vw].mean(axis=0)

    vd = pd.read_csv(args.viability_doses, sep="\t")
    vf = pd.read_csv(args.viability_fits, sep="\t").set_index("compound")
    rows_s = []
    for comp in compounds:
        cw = wells[(wells.compound == comp) & ~wells.is_vehicle]
        dists = {}
        for d, g in cw.groupby("dose_nM"):
            dists[d] = float(np.linalg.norm(L[g.index.to_numpy()].mean(axis=0) - vmean))
        led_tx = next((d for d in sorted(dists) if dists[d] > thr), np.nan)
        v = vd[vd.compound == comp].sort_values("dose_nM")
        led_via = next((r.dose_nM for r in v.itertuples() if r.viability_model < args.viability_level), np.nan)
        c_sig = cell[(cell.compound == comp)]
        w_sig = well[(well.compound == comp)]
        cs = set(c_sig.gene[c_sig.q_holm < args.alpha]); ws = set(w_sig.gene[w_sig.q_bh < args.alpha])
        rows_s.append({"compound": comp,
                       "target": obs.loc[obs.compound == comp, "target"].astype(str).iloc[0] if "target" in obs else "",
                       "genes_tested": int(len(c_sig)),
                       "cell_level_holm": len(cs), "cell_level_bh": int((c_sig.q_bh < args.alpha).sum()),
                       "well_level_holm": int((w_sig.q_holm < args.alpha).sum()), "well_level_bh": len(ws),
                       "cell_holm_also_well_bh": len(cs & ws),
                       **{f"tx_distance_{int(d)}nM": round(x / float(np.median(null)), 2) for d, x in dists.items()},
                       "lowest_tx_dose_nM": led_tx, "lowest_cytotoxic_dose_nM": led_via,
                       "viability_top_dose": float(v.viability_model.iloc[-1]) if len(v) else np.nan,
                       "viability_ec50_nM": float(vf.loc[comp, "ec50"]) if comp in vf.index and vf.loc[comp, "ec50_reliable"] else np.nan})
    summ = pd.DataFrame(rows_s).sort_values("well_level_bh", ascending=False)
    summ.to_csv(args.out_summary, sep="\t", index=False)

    any_cell_holm = set(cell.gene[cell.q_holm < args.alpha])
    any_cell_bh = set(cell.gene[cell.q_bh < args.alpha])
    any_well_bh = set(well.gene[well.q_bh < args.alpha])
    any_well_holm = set(well.gene[well.q_holm < args.alpha])
    both = summ.dropna(subset=["lowest_tx_dose_nM", "lowest_cytotoxic_dose_nM"])
    earlier = int((both.lowest_tx_dose_nM < both.lowest_cytotoxic_dose_nM).sum())
    same = int((both.lowest_tx_dose_nM == both.lowest_cytotoxic_dose_nM).sum())
    later = int((both.lowest_tx_dose_nM > both.lowest_cytotoxic_dose_nM).sum())
    tx_only = int((summ.lowest_tx_dose_nM.notna() & summ.lowest_cytotoxic_dose_nM.isna()).sum())
    via_only = int((summ.lowest_tx_dose_nM.isna() & summ.lowest_cytotoxic_dose_nM.notna()).sum())
    fold = np.log10(both.lowest_cytotoxic_dose_nM / both.lowest_tx_dose_nM)
    info = {"cell_line": cl, "cells": int(a.n_obs), "compounds": len(compounds), "wells": int(len(wells)),
            "vehicle_wells": int(len(vw)), "tests": int(len(cell)),
            "genes_dose_dependent_any_compound": {"cell_holm": len(any_cell_holm), "cell_bh": len(any_cell_bh),
                                                  "well_holm": len(any_well_holm), "well_bh": len(any_well_bh),
                                                  "cell_holm_and_well_bh": len(any_cell_holm & any_well_bh)},
            "compound_gene_pairs": {"cell_holm": int((cell.q_holm < args.alpha).sum()),
                                    "cell_bh": int((cell.q_bh < args.alpha).sum()),
                                    "well_bh": int((well.q_bh < args.alpha).sum())},
            "compounds_with_response": {"cell_holm": int((summ.cell_level_holm > 0).sum()),
                                        "well_bh": int((summ.well_level_bh > 0).sum()),
                                        "transcriptional_distance": int(summ.lowest_tx_dose_nM.notna().sum())},
            "potency": {"viability_level": args.viability_level, "transcription_first": earlier,
                        "same_dose": same, "cytotoxicity_first": later,
                        "transcription_only": tx_only, "cytotoxicity_only": via_only,
                        "median_log10_fold_tx_earlier": float(np.median(fold)) if len(fold) else None},
            "tx_null": {"vehicle_well_pairs": int(len(null)), "median": float(np.median(null)), "max": thr},
            "nonconverged_cell": int((~cell.converged).sum()), "nonconverged_well": int((~well.converged).sum())}
    with open(args.out_json, "w") as fh:
        json.dump(info, fh, indent=1, default=str)

    fig, ax = plt.subplots(1, 3, figsize=(17, 5))
    ax[0].scatter(summ.cell_level_holm + 1, summ.well_level_bh + 1, s=12, alpha=0.7)
    lim = max(summ.cell_level_holm.max(), summ.well_level_bh.max()) + 2
    ax[0].plot([1, lim], [1, lim], c="grey", ls="--")
    ax[0].set(xscale="log", yscale="log", xlabel="dose-dependent genes, cell level (Holm)",
              ylabel="dose-dependent genes, well level (BH)", title=f"{cl}: cells vs wells as samples")
    dcols = sorted([c for c in summ.columns if c.startswith("tx_distance_")], key=lambda c: int(c.split("_")[2][:-2]))
    for r in summ.head(12).itertuples():
        ax[1].plot([int(c.split("_")[2][:-2]) for c in dcols], [getattr(r, c) for c in dcols], marker="o", label=r.compound[:22])
    ax[1].axhline(thr / np.median(null), c="red", ls="--", label="vehicle-well null max")
    ax[1].set(xscale="log", yscale="log", xlabel="dose (nM)", ylabel="distance from vehicle / null median",
              title="Transcriptional response by dose (12 strongest)")
    ax[1].legend(fontsize=6)
    order = [10, 100, 1000, 10000]
    m = pd.crosstab(both.lowest_tx_dose_nM, both.lowest_cytotoxic_dose_nM).reindex(index=order, columns=order, fill_value=0)
    ax[2].imshow(m.to_numpy(), cmap="Blues")
    for i in range(4):
        for j in range(4):
            ax[2].text(j, i, int(m.iloc[i, j]), ha="center", va="center")
    ax[2].set_xticks(range(4), order); ax[2].set_yticks(range(4), order)
    ax[2].set(xlabel=f"lowest dose with viability < {args.viability_level:g} (nM)",
              ylabel="lowest dose with transcriptional response (nM)",
              title="Transcription vs cytotoxicity (above diagonal: transcription first)")
    fig.tight_layout(); fig.savefig(args.out_plot, dpi=120); plt.close(fig)

    gd = info["genes_dose_dependent_any_compound"]
    pr = info["potency"]
    L_ = [f"# Dose-dependent transcription: {cl}", "",
          f"{info['cells']} cells, {info['compounds']} compounds, {info['wells']} wells ({info['vehicle_wells']} vehicle). "
          f"{info['tests']} compound x gene tests.", "",
          "## Genes that change with dose", "",
          "| test | samples | correction | genes significant for >= 1 compound | compound x gene pairs |",
          "|---|---|---|---|---|",
          f"| authors' cell-level quasi-Poisson | cells | Holm, all tests | {gd['cell_holm']} | {info['compound_gene_pairs']['cell_holm']} |",
          f"| authors' cell-level quasi-Poisson | cells | BH, all tests | {gd['cell_bh']} | {info['compound_gene_pairs']['cell_bh']} |",
          f"| well-level quasi-Poisson + replicate | wells | Holm, all tests | {gd['well_holm']} | {int((well.q_holm < args.alpha).sum())} |",
          f"| well-level quasi-Poisson + replicate | wells | BH, all tests | {gd['well_bh']} | {info['compound_gene_pairs']['well_bh']} |",
          "",
          f"The paper reports 6,238 genes dose-dependent in at least one of three cell lines (A549, K562, MCF7); "
          f"this is A549 alone. {gd['cell_holm_and_well_bh']} genes are significant at cell level (Holm) and at well level (BH).", "",
          f"Compounds with at least one dose-dependent gene: {info['compounds_with_response']['cell_holm']} (cell level), "
          f"{info['compounds_with_response']['well_bh']} (well level).", "",
          "## Transcription versus cytotoxicity", "",
          f"Lowest dose whose two-well profile lies farther from vehicle than any vehicle well pair "
          f"({info['tx_null']['vehicle_well_pairs']} pairs), compared with the lowest dose where viability falls below "
          f"{args.viability_level:g}.", "",
          f"- {info['compounds_with_response']['transcriptional_distance']} of {info['compounds']} compounds change transcription at some dose.",
          f"- Both observed: transcription first in **{pr['transcription_first']}**, same dose in {pr['same_dose']}, "
          f"cytotoxicity first in {pr['cytotoxicity_first']}.",
          f"- Transcription without cytotoxicity in the tested range: {pr['transcription_only']}; cytotoxicity without a "
          f"transcriptional change: {pr['cytotoxicity_only']}.", "",
          "## Top 25 compounds by well-level dose-dependent genes", "",
          "| compound | target | genes tested | cell Holm | well BH | lowest transcriptional dose | lowest cytotoxic dose | viability at top dose |",
          "|---|---|---|---|---|---|---|---|"]
    for r in summ.head(25).itertuples():
        f = lambda x: "none" if pd.isna(x) else f"{x:g}"
        L_.append(f"| {r.compound} | {str(r.target)[:30]} | {r.genes_tested} | {r.cell_level_holm} | {r.well_level_bh} | "
                  f"{f(r.lowest_tx_dose_nM)} | {f(r.lowest_cytotoxic_dose_nM)} | {r.viability_top_dose:.2f} |")
    if info["nonconverged_cell"] or info["nonconverged_well"]:
        L_ += ["", f"Fits not converged (p set to 1): {info['nonconverged_cell']} cell-level, {info['nonconverged_well']} well-level."]
    with open(args.out_report, "w") as fh:
        fh.write("\n".join(L_) + "\n")
    print("\n".join(L_))


if __name__ == "__main__":
    main()
