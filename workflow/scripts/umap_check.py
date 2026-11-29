#!/usr/bin/env python
"""Sanity-check embedding: do known responses separate as in the paper?

Normalise (total counts to 1e4, log1p), select highly variable genes, PCA,
kNN graph, UMAP and Leiden clusters. Then quantify, for comparison with
Srivatsan et al. 2020:
  - triamcinolone acetonide: share of its cells in its main cluster, and share
    of that cluster made of triamcinolone cells (paper: a cluster 95% of whose
    cells are triamcinolone-treated, in A549);
  - "shifted fraction" per compound x dose: share of cells outside vehicle
    territory (the clusters holding 90% of vehicle cells). HDAC inhibitors
    should top this list (the paper's most prominent response);
  - trametinib: share of its top-dose cells' cluster made of HSP90 inhibitors.
"""
import argparse
import json

import anndata
import matplotlib
import numpy as np
import pandas as pd
import scanpy as sc

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402


def classify(obs):
    t = obs.get("target", pd.Series("", index=obs.index)).astype(str)
    comp = obs["compound"].astype(str)
    cls = pd.Series("other", index=obs.index)
    cls[t.str.contains("HDAC", case=False)] = "HDAC inhibitor"
    cls[t.str.contains("HSP", case=False)] = "HSP90 inhibitor"
    cls[comp.str.contains("Trametinib", case=False)] = "Trametinib (MEK)"
    cls[comp.str.contains("Triamcinolone|Prednisone|Meprednisone", case=False)] = "Glucocorticoid"
    cls[obs["is_vehicle"].astype(bool)] = "Vehicle"
    return cls


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--h5ad", required=True)
    ap.add_argument("--n-top-genes", type=int, default=2000)
    ap.add_argument("--n-pcs", type=int, default=30)
    ap.add_argument("--leiden-resolution", type=float, default=1.0)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--out-coords", required=True)
    ap.add_argument("--out-shift", required=True)
    ap.add_argument("--out-plot", required=True)
    ap.add_argument("--out-report", required=True)
    ap.add_argument("--out-json", required=True)
    args = ap.parse_args()

    a = sc.read_h5ad(args.h5ad)
    cl = str(a.obs["cell_line"].iloc[0])
    sc.pp.filter_genes(a, min_cells=max(3, int(0.001 * a.n_obs)))
    sc.pp.normalize_total(a, target_sum=1e4)
    sc.pp.log1p(a)
    sc.pp.highly_variable_genes(a, n_top_genes=min(args.n_top_genes, a.n_vars - 1), flavor="seurat")
    n_pcs = min(args.n_pcs, int(a.var.highly_variable.sum()) - 1, a.n_obs - 1)
    sc.pp.pca(a, n_comps=n_pcs, mask_var="highly_variable", random_state=args.seed)
    sc.pp.neighbors(a, n_neighbors=15, n_pcs=n_pcs, random_state=args.seed)
    sc.tl.umap(a, random_state=args.seed)
    sc.tl.leiden(a, resolution=args.leiden_resolution, flavor="igraph", n_iterations=2,
                 directed=False, random_state=args.seed, key_added="leiden")
    a.obs["class"] = classify(a.obs)

    o = a.obs.copy()
    o["umap1"], o["umap2"] = a.obsm["X_umap"][:, 0], a.obsm["X_umap"][:, 1]
    keep = [c for c in ["compound", "dose_nM", "replicate", "is_vehicle", "target", "class", "leiden",
                        "proliferation_index", "umap1", "umap2"] if c in o.columns]
    o[keep].assign(leiden=o.leiden.astype(str), compound=o.compound.astype(str)).to_parquet(args.out_coords)

    info = {"cell_line": cl, "cells": int(a.n_obs), "genes_after_filter": int(a.n_vars),
            "n_clusters": int(o.leiden.nunique()), "n_pcs": n_pcs}

    # Vehicle territory and shifted fraction
    veh_share = o[o.is_vehicle].leiden.value_counts(normalize=True).sort_values(ascending=False)
    territory = set(veh_share.index[: int(np.searchsorted(veh_share.cumsum().to_numpy(), 0.9) + 1)])
    o["outside_vehicle"] = ~o.leiden.isin(territory)
    shift = (o[~o.is_vehicle].groupby(["compound", "dose_nM"], observed=True)
             .agg(cells=("outside_vehicle", "size"), shifted_fraction=("outside_vehicle", "mean"),
                  cls=("class", "first")).reset_index().sort_values("shifted_fraction", ascending=False))
    shift.to_csv(args.out_shift, sep="\t", index=False)
    info["vehicle_territory_clusters"] = sorted(territory)
    info["vehicle_cells_outside_territory"] = round(float(o[o.is_vehicle].outside_vehicle.mean()), 3)
    by_class = shift.groupby(["cls", "dose_nM"]).shifted_fraction.mean().unstack().round(3)
    info["shifted_fraction_by_class_and_dose"] = by_class.to_dict(orient="index")

    # Triamcinolone cluster
    tri = o[o.compound.astype(str).str.contains("Triamcinolone", case=False)]
    if len(tri):
        main_cl = tri.leiden.value_counts().idxmax()
        in_main = tri.leiden.eq(main_cl).mean()
        purity = (o.leiden.eq(main_cl) & o.compound.astype(str).str.contains("Triamcinolone", case=False)).sum() / o.leiden.eq(main_cl).sum()
        gc = o.leiden.eq(main_cl) & o["class"].eq("Glucocorticoid")
        info["triamcinolone"] = {"cells": int(len(tri)), "main_cluster": str(main_cl),
                                 "share_of_its_cells_in_main_cluster": round(float(in_main), 3),
                                 "share_of_cluster_that_is_triamcinolone": round(float(purity), 3),
                                 "share_of_cluster_that_is_any_glucocorticoid": round(float(gc.sum() / o.leiden.eq(main_cl).sum()), 3),
                                 "main_cluster_in_vehicle_territory": bool(main_cl in territory)}
    # Trametinib near HSP90
    tra = o[o["class"].eq("Trametinib (MEK)") & (o.dose_nM >= o.dose_nM.max())]
    if len(tra):
        tcl = tra.leiden.value_counts().idxmax()
        members = o[o.leiden.eq(tcl)]
        info["trametinib_top_dose"] = {"cells": int(len(tra)), "main_cluster": str(tcl),
                                       "share_in_main_cluster": round(float(tra.leiden.eq(tcl).mean()), 3),
                                       "cluster_share_hsp90_inhibitors": round(float(members["class"].eq("HSP90 inhibitor").mean()), 3),
                                       "cluster_share_vehicle": round(float(members["class"].eq("Vehicle").mean()), 3)}
    with open(args.out_json, "w") as fh:
        json.dump(info, fh, indent=1, default=str)

    # Figure
    colors = {"Vehicle": "#bbbbbb", "other": "#e8e8e8", "HDAC inhibitor": "#1f3b99", "HSP90 inhibitor": "#8e44ad",
              "Trametinib (MEK)": "#d62728", "Glucocorticoid": "#2ca02c"}
    fig, ax = plt.subplots(2, 3, figsize=(18, 11))
    ax = ax.ravel()
    order = ["other", "Vehicle", "HSP90 inhibitor", "Glucocorticoid", "Trametinib (MEK)", "HDAC inhibitor"]
    for c in order:
        s = o[o["class"] == c]
        ax[0].scatter(s.umap1, s.umap2, s=1, c=colors[c], label=f"{c} ({len(s)})", rasterized=True)
    ax[0].legend(markerscale=8, fontsize=8); ax[0].set_title(f"{cl}: compound class")
    hd = o["class"].eq("HDAC inhibitor")
    ax[1].scatter(o.umap1, o.umap2, s=1, c="#e8e8e8", rasterized=True)
    sca = ax[1].scatter(o[hd].umap1, o[hd].umap2, s=1, c=np.log10(o[hd].dose_nM), cmap="viridis", rasterized=True)
    fig.colorbar(sca, ax=ax[1], label="log10 dose (nM)"); ax[1].set_title("HDAC inhibitors by dose")
    tm = o.compound.astype(str).str.contains("Triamcinolone", case=False)
    ax[2].scatter(o.umap1, o.umap2, s=1, c="#e8e8e8", rasterized=True)
    ax[2].scatter(o[tm].umap1, o[tm].umap2, s=2, c="#2ca02c", rasterized=True)
    ax[2].set_title(f"Triamcinolone acetonide ({int(tm.sum())} cells)")
    if "proliferation_index" in o.columns:
        sp = ax[3].scatter(o.umap1, o.umap2, s=1, c=o.proliferation_index, cmap="magma", rasterized=True)
        fig.colorbar(sp, ax=ax[3], label="proliferation index"); ax[3].set_title("Proliferation index")
    else:
        ax[3].axis("off")
    for k, lab in enumerate(o.leiden.astype(str).unique()):
        s = o[o.leiden.astype(str) == lab]
        ax[4].scatter(s.umap1, s.umap2, s=1, rasterized=True)
        ax[4].text(s.umap1.median(), s.umap2.median(), lab, fontsize=7, weight="bold")
    ax[4].set_title(f"Leiden clusters ({info['n_clusters']}); vehicle territory: {', '.join(sorted(territory))}")
    top = shift.head(20).iloc[::-1]
    ax[5].barh([f"{c[:28]} {d:g}" for c, d in zip(top.compound, top.dose_nM)], top.shifted_fraction,
               color=[colors.get(c, "#999999") for c in top.cls])
    ax[5].set(xlabel="fraction of cells outside vehicle territory", title="Most shifted compound-doses")
    ax[5].tick_params(axis="y", labelsize=7)
    for x in ax[:5]:
        x.set_xticks([]); x.set_yticks([])
    fig.tight_layout(); fig.savefig(args.out_plot, dpi=120); plt.close(fig)

    L = [f"# Sanity-check embedding: {cl}", "",
         f"{info['cells']} cells, {info['genes_after_filter']} genes, {n_pcs} PCs, {info['n_clusters']} Leiden clusters.",
         f"Vehicle territory (clusters holding 90% of vehicle cells): {', '.join(sorted(territory))}; "
         f"{info['vehicle_cells_outside_territory']:.1%} of vehicle cells fall outside it.", ""]
    if "triamcinolone" in info:
        t = info["triamcinolone"]
        L += ["## Triamcinolone acetonide (paper: a distinct A549 cluster, 95% of its cells triamcinolone-treated)", "",
              f"- {t['share_of_its_cells_in_main_cluster']:.0%} of triamcinolone cells sit in cluster {t['main_cluster']}.",
              f"- That cluster is {t['share_of_cluster_that_is_triamcinolone']:.0%} triamcinolone and "
              f"{t['share_of_cluster_that_is_any_glucocorticoid']:.0%} any glucocorticoid in the panel; "
              f"inside vehicle territory: {t['main_cluster_in_vehicle_territory']}.", ""]
    L += ["## Shifted fraction by compound class and dose (paper: HDAC inhibitors the most prominent response)", "",
          by_class.to_markdown() if hasattr(by_class, "to_markdown") else by_class.to_string(), "",
          "## Top 20 compound-doses by shifted fraction", ""]
    L += [f"- {r.compound} | {r.dose_nM:g} nM ({r.cls}): {r.shifted_fraction:.0%} of {r.cells} cells"
          for r in shift.head(20).itertuples()]
    if "trametinib_top_dose" in info:
        t = info["trametinib_top_dose"]
        L += ["", "## Trametinib at the top dose (paper: near HSP90 inhibitors in A549 and K562, not MCF7)", "",
              f"- {t['share_in_main_cluster']:.0%} of its cells in cluster {t['main_cluster']}, which is "
              f"{t['cluster_share_hsp90_inhibitors']:.0%} HSP90-inhibitor cells and {t['cluster_share_vehicle']:.0%} vehicle."]
    with open(args.out_report, "w") as fh:
        fh.write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
