#!/usr/bin/env python
"""Pseudobulk counts per compound x dose x replicate, plus replicate concordance.

Sums raw counts over the cells of each sample (compound, dose, replicate).
Concordance checks:
  - whole cell line: Pearson r between the two replicates' aggregate profiles
    (log1p CPM), the check the paper reports as r = 0.99;
  - per compound-dose: r between the two replicate pseudobulks, over genes with
    mean CPM >= --min-cpm, as a per-sample reliability measure.
"""
import argparse
import json

import anndata
import matplotlib
import numpy as np
import pandas as pd
import scipy.sparse as sp

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

ANNOT = ["target", "pathway", "pathway_level_1", "pathway_level_2"]


def log_cpm(counts):
    counts = np.asarray(counts, dtype=float)
    lib = counts.sum(axis=-1, keepdims=True)
    return np.log1p(counts / np.where(lib > 0, lib, 1) * 1e6)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--h5ad", required=True)
    ap.add_argument("--min-cells", type=int, required=True)
    ap.add_argument("--min-cpm", type=float, default=10.0)
    ap.add_argument("--out-h5ad", required=True)
    ap.add_argument("--out-samples", required=True)
    ap.add_argument("--out-concordance", required=True)
    ap.add_argument("--out-plot", required=True)
    ap.add_argument("--out-report", required=True)
    ap.add_argument("--out-json", required=True)
    args = ap.parse_args()

    a = anndata.read_h5ad(args.h5ad)
    cl = str(a.obs["cell_line"].iloc[0])
    keys = ["compound", "dose_nM", "replicate"]
    obs = a.obs[keys + ["is_vehicle"]].copy()
    obs["sample"] = (obs.compound.astype(str) + "|" + obs.dose_nM.map("{:g}".format) + "|" + obs.replicate.astype(str))
    codes, uniq = pd.factorize(obs["sample"], sort=True)
    G = sp.csr_matrix((np.ones(len(codes)), (codes, np.arange(len(codes)))), shape=(len(uniq), len(codes)))
    pb = (G @ a.X.tocsr()).tocsr()
    pb.data = np.rint(pb.data)

    first = obs.groupby("sample", observed=True)[keys + ["is_vehicle"]].first().loc[uniq]
    samples = first.copy()
    samples["n_cells"] = np.bincount(codes, minlength=len(uniq))
    samples["total_counts"] = np.asarray(pb.sum(axis=1)).ravel()
    samples["low_cells"] = samples.n_cells < args.min_cells
    for c in ANNOT + ["proliferation_index"]:
        if c in a.obs.columns:
            col = a.obs[c]
            if pd.api.types.is_numeric_dtype(col):
                samples[f"mean_{c}"] = col.groupby(obs["sample"].to_numpy(), observed=True).mean().loc[uniq].to_numpy()
            else:
                samples[c] = col.astype(str).groupby(obs["sample"].to_numpy()).agg(
                    lambda s: s.mode().iat[0]).loc[uniq].to_numpy()
    samples.index.name = "sample"
    for c in ["compound", "replicate"]:
        samples[c] = samples[c].astype(str)

    out = anndata.AnnData(X=pb.astype(np.float32), obs=samples, var=a.var.copy())
    out.uns["pseudobulk"] = {"cell_line": cl, "min_cells": args.min_cells}
    out.write_h5ad(args.out_h5ad, compression="gzip")
    samples.to_csv(args.out_samples, sep="\t")

    # Whole-cell-line replicate concordance
    reps = sorted(obs.replicate.astype(str).unique())
    info = {"cell_line": cl, "n_samples": int(len(samples)), "n_low_cells": int(samples.low_cells.sum()),
            "median_cells_per_sample": float(samples.n_cells.median()), "replicates": reps}
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.5))
    if len(reps) >= 2:
        rep_codes = pd.Categorical(obs.replicate.astype(str), categories=reps).codes
        R = sp.csr_matrix((np.ones(len(rep_codes)), (rep_codes, np.arange(len(rep_codes)))),
                          shape=(len(reps), len(rep_codes)))
        agg = np.asarray((R @ a.X.tocsr()).todense())
        lc = log_cpm(agg)
        expressed = (agg > 0).all(axis=0)
        r_all = float(np.corrcoef(lc[0, expressed], lc[1, expressed])[0, 1])
        info["whole_line_pearson_r"] = round(r_all, 4)
        info["whole_line_genes_used"] = int(expressed.sum())
        ax[0].scatter(lc[0, expressed], lc[1, expressed], s=2, alpha=0.4, rasterized=True)
        ax[0].set(xlabel=f"{reps[0]} log1p CPM", ylabel=f"{reps[1]} log1p CPM",
                  title=f"{cl}: aggregate profiles, r = {r_all:.3f} (paper: 0.99)")

        # Per compound-dose concordance
        lcpm_pb = log_cpm(pb.toarray()) if pb.shape[0] * pb.shape[1] < 2e8 else None
        rows = []
        for (comp, dose), grp in samples.groupby(["compound", "dose_nM"], observed=True):
            if grp.replicate.nunique() < 2:
                continue
            i, j = [samples.index.get_loc(s) for s in grp.sort_values("replicate").index[:2]]
            if lcpm_pb is not None:
                x, y = lcpm_pb[i], lcpm_pb[j]
            else:
                x, y = log_cpm(pb[i].toarray())[0], log_cpm(pb[j].toarray())[0]
            keep = (np.expm1(x) + np.expm1(y)) / 2 >= args.min_cpm
            r = float(np.corrcoef(x[keep], y[keep])[0, 1]) if keep.sum() > 10 else np.nan
            rows.append({"compound": comp, "dose_nM": dose, "r": r, "genes_used": int(keep.sum()),
                         "min_cells": int(grp.n_cells.min()), "max_cells": int(grp.n_cells.max())})
        conc = pd.DataFrame(rows)
        conc.to_csv(args.out_concordance, sep="\t", index=False)
        if len(conc):
            info["per_condition_r_median"] = round(float(conc.r.median()), 4)
            info["per_condition_r_q05"] = round(float(conc.r.quantile(0.05)), 4)
            ax[1].scatter(conc.min_cells, conc.r, s=6, alpha=0.6)
            ax[1].axvline(args.min_cells, color="red", ls="--", label=f"min cells {args.min_cells}")
            ax[1].set(xscale="log", xlabel="cells in the smaller replicate", ylabel="replicate Pearson r",
                      title="Per compound-dose replicate agreement"); ax[1].legend()
    else:
        pd.DataFrame(columns=["compound", "dose_nM", "r", "genes_used", "min_cells", "max_cells"]).to_csv(
            args.out_concordance, sep="\t", index=False)
        ax[0].text(0.5, 0.5, "single replicate", ha="center"); ax[1].axis("off")
    fig.tight_layout(); fig.savefig(args.out_plot, dpi=130); plt.close(fig)

    with open(args.out_json, "w") as fh:
        json.dump(info, fh, indent=1)
    L = [f"# Pseudobulk: {cl}", "",
         f"Samples (compound x dose x replicate): {info['n_samples']}; median {info['median_cells_per_sample']:.0f} cells per sample.",
         f"Samples below {args.min_cells} cells (flagged `low_cells`, kept in the file): {info['n_low_cells']}.", ""]
    if "whole_line_pearson_r" in info:
        L += ["## Replicate concordance", "",
              f"- Whole cell line, aggregate profiles: Pearson r = **{info['whole_line_pearson_r']}** over "
              f"{info['whole_line_genes_used']} genes detected in both replicates (paper reports 0.99).",
              f"- Per compound-dose (genes with mean CPM >= {args.min_cpm:g}): median r = {info.get('per_condition_r_median')}, "
              f"5th percentile {info.get('per_condition_r_q05')}.", ""]
        if len(conc):
            worst = conc.sort_values("r").head(10)
            L += ["Lowest agreement:", ""] + [f"- {r.compound} | {r.dose_nM:g} nM: r = {r.r:.3f} "
                                              f"(cells {r.min_cells} / {r.max_cells})" for r in worst.itertuples()]
    with open(args.out_report, "w") as fh:
        fh.write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
