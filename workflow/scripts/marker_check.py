#!/usr/bin/env python
"""Known-response check: do canonical marker genes move as expected?

For each marker set (config `markers`): select compounds by name or target,
compute log2 fold change of each marker gene against vehicle from pseudobulk
counts (CPM with a pseudocount of 1), at each dose, pooling replicates and
separately per replicate. A set passes when, at the top dose, the median marker
log2FC is in the expected direction with magnitude >= --min-lfc and both
replicates agree in sign for most markers. Embedding-independent, so it
complements the UMAP check.
"""
import argparse
import json

import anndata
import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402


def cpm(mat):
    lib = mat.sum(axis=1, keepdims=True)
    return mat / np.where(lib > 0, lib, 1) * 1e6


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--h5ad", required=True, help="pseudobulk.h5ad")
    ap.add_argument("--markers-json", required=True)
    ap.add_argument("--min-lfc", type=float, default=0.5)
    ap.add_argument("--out-table", required=True)
    ap.add_argument("--out-plot", required=True)
    ap.add_argument("--out-report", required=True)
    ap.add_argument("--out-json", required=True)
    args = ap.parse_args()
    marker_sets = json.loads(args.markers_json)

    pb = anndata.read_h5ad(args.h5ad)
    cl = str(pb.uns.get("pseudobulk", {}).get("cell_line", ""))
    s = pb.obs.copy()
    s["compound"] = s["compound"].astype(str)
    s["replicate"] = s["replicate"].astype(str)
    target = s["target"].astype(str) if "target" in s.columns else pd.Series("", index=s.index)
    X = np.asarray(pb.X.todense()) if hasattr(pb.X, "todense") else np.asarray(pb.X)
    genes = pd.Index(pb.var_names.astype(str))

    veh = s.is_vehicle.astype(bool).to_numpy()
    veh_all = cpm(X[veh].sum(axis=0, keepdims=True))[0]
    veh_rep = {r: cpm(X[veh & (s.replicate == r).to_numpy()].sum(axis=0, keepdims=True))[0]
               for r in sorted(s.replicate.unique())}

    rows, results = [], []
    for m in marker_sets:
        sel = pd.Series(False, index=s.index)
        for c in m.get("compounds", []):
            sel |= s.compound.str.contains(c, case=False, regex=False)
        if m.get("target"):
            sel |= target.str.contains(m["target"], case=False, regex=False)
        sel &= ~s.is_vehicle.astype(bool)
        present = [g for g in m["genes"] if g in genes]
        gi = [genes.get_loc(g) for g in present]
        comps = sorted(s.loc[sel, "compound"].unique())
        for comp in comps:
            for dose in sorted(s.loc[sel & (s.compound == comp), "dose_nM"].unique()):
                idx = (sel & (s.compound == comp) & (s.dose_nM == dose)).to_numpy()
                pooled = cpm(X[idx].sum(axis=0, keepdims=True))[0]
                rec = {"set": m["name"], "compound": comp, "dose_nM": dose, "cells": int(s.loc[idx, "n_cells"].sum())}
                for g, k in zip(present, gi):
                    row = dict(rec, gene=g, lfc=float(np.log2((pooled[k] + 1) / (veh_all[k] + 1))))
                    for r, vr in veh_rep.items():
                        ridx = idx & (s.replicate == r).to_numpy()
                        if ridx.any():
                            pr = cpm(X[ridx].sum(axis=0, keepdims=True))[0]
                            row[f"lfc_{r}"] = float(np.log2((pr[k] + 1) / (vr[k] + 1)))
                    rows.append(row)
        # verdict at the top dose, averaged over the set's compounds
        tab = pd.DataFrame([r for r in rows if r["set"] == m["name"]])
        verdict = {"set": m["name"], "direction": m.get("direction", "report"), "compounds": comps,
                   "genes_found": present, "genes_missing": [g for g in m["genes"] if g not in genes]}
        if len(tab):
            top = tab[tab.dose_nM == tab.dose_nM.max()]
            per_gene = top.groupby("gene").lfc.mean()
            rep_cols = [c for c in top.columns if c.startswith("lfc_rep")]
            agree = (top.groupby("gene")[rep_cols].mean().apply(np.sign).nunique(axis=1) == 1).mean() if len(rep_cols) >= 2 else np.nan
            med = float(per_gene.median())
            verdict.update(top_dose_nM=float(tab.dose_nM.max()), median_lfc_top_dose=round(med, 3),
                           per_gene_lfc_top_dose=per_gene.round(2).to_dict(),
                           replicate_sign_agreement=None if pd.isna(agree) else round(float(agree), 2))
            sign = {"up": 1, "down": -1}.get(m.get("direction", "report"))
            if sign is None:
                verdict["pass"] = None
            else:
                verdict["pass"] = bool(sign * med >= args.min_lfc and (pd.isna(agree) or agree >= 0.5))
        results.append(verdict)

    table = pd.DataFrame(rows)
    table.to_csv(args.out_table, sep="\t", index=False)
    with open(args.out_json, "w") as fh:
        json.dump(results, fh, indent=1, default=str)

    # Heatmaps: one panel per set, genes x dose (mean over the set's compounds)
    n = max(len(results), 1)
    fig, ax = plt.subplots(1, n, figsize=(4.2 * n, 3.6), squeeze=False)
    for k, v in enumerate(results):
        t = table[table.set == v["set"]] if len(table) else table
        if not len(t):
            ax[0, k].axis("off"); continue
        hm = t.groupby(["gene", "dose_nM"]).lfc.mean().unstack()
        im = ax[0, k].imshow(hm.to_numpy(), cmap="RdBu_r", vmin=-3, vmax=3, aspect="auto")
        ax[0, k].set_xticks(range(hm.shape[1]), [f"{d:g}" for d in hm.columns], rotation=45)
        ax[0, k].set_yticks(range(hm.shape[0]), hm.index)
        ax[0, k].set_title(f"{v['set']}\n({v['direction']})", fontsize=9); ax[0, k].set_xlabel("dose (nM)")
    fig.colorbar(im, ax=ax.ravel().tolist(), label="log2FC vs vehicle")
    fig.suptitle(f"{cl}: known marker responses", y=1.02)
    fig.savefig(args.out_plot, dpi=130, bbox_inches="tight"); plt.close(fig)

    L = [f"# Known-response marker check: {cl}", "",
         f"log2 fold change vs vehicle from pseudobulk CPM (pseudocount 1). A set passes when the median marker log2FC "
         f"at the top dose is in the expected direction with magnitude >= {args.min_lfc:g} and the replicates agree in sign "
         f"for at least half of the markers.", "",
         "| marker set | compounds | expected | median log2FC at top dose | replicate sign agreement | result |",
         "|---|---|---|---|---|---|"]
    for v in results:
        res = {True: "pass", False: "**fail**", None: "reported"}.get(v.get("pass"), "no data")
        comps = ", ".join(v["compounds"]) if len(v["compounds"]) <= 3 else f"{len(v['compounds'])} compounds"
        L.append(f"| {v['set']} | {comps} | {v['direction']} | {v.get('median_lfc_top_dose', 'n/a')} | "
                 f"{v.get('replicate_sign_agreement', 'n/a')} | {res} |")
    L += [""]
    for v in results:
        L.append(f"- **{v['set']}** per-gene log2FC at top dose: {v.get('per_gene_lfc_top_dose', {})}"
                 + (f"; missing genes: {v['genes_missing']}" if v["genes_missing"] else ""))
    with open(args.out_report, "w") as fh:
        fh.write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
