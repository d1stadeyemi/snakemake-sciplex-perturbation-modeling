#!/usr/bin/env python
"""Sanity-check embedding built as the authors did, with checks against the paper.

Mirrors large_screen/Notebook3_preprocess_data.R (cole-trapnell-lab/sci-plex):
  - genes detected in > 5% of cells for at least one compound (doses pooled);
  - log normalisation by size factor, genes scaled, PCA with 25 components;
  - residual model ~log(n_umi) + replicate removed from the PCs (as Monocle 3's
    residual_model_formula_str does);
  - UMAP with cosine distance, 20 neighbours, min_dist 0.1; Leiden on the PCs.

Checks, reported as numbers:
  - triamcinolone acetonide (the only active glucocorticoid in the panel;
    prednisone and meprednisone are prodrugs activated in the liver):
    its main cluster's purity (paper: 95%) and kNN enrichment, i.e. how much
    more often its cells neighbour each other than chance predicts;
  - shifted fraction per compound x dose: share of cells outside vehicle
    territory (clusters holding 90% of vehicle cells); HDAC inhibitors expected on top;
  - trametinib at the top dose: kNN enrichment for HSP90-inhibitor neighbours
    (paper: trametinib cells sit near HSP90 inhibitors in A549 and K562).
"""
import argparse
import json

import anndata
import matplotlib
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402


def classify(obs):
    t = obs.get("target", pd.Series("", index=obs.index)).astype(str)
    comp = obs["compound"].astype(str)
    cls = pd.Series("other", index=obs.index)
    cls[t.str.contains("HDAC", case=False)] = "HDAC inhibitor"
    cls[t.str.contains("HSP", case=False)] = "HSP90 inhibitor"
    cls[comp.str.contains("Trametinib", case=False)] = "Trametinib (MEK)"
    cls[comp.str.contains("Triamcinolone", case=False)] = "Triamcinolone (GR agonist)"
    cls[obs["is_vehicle"].astype(bool)] = "Vehicle"
    return cls


def expressed_genes(X, groups, min_frac):
    """Genes detected in more than min_frac of cells in at least one group."""
    codes, uniq = pd.factorize(groups)
    G = sp.csr_matrix((np.ones(len(codes)), (codes, np.arange(len(codes)))), shape=(len(uniq), len(codes)))
    B = X.copy(); B.data = (B.data > 0).astype(np.float32)
    frac = (G @ B).toarray() / np.bincount(codes)[:, None]
    return (frac > min_frac).any(axis=0)


def knn_enrichment(conn, group, target):
    """Mean share of a group's kNN neighbours that are in target, divided by the target's overall share."""
    if group.sum() == 0 or target.sum() == 0:
        return np.nan, np.nan
    rows = conn[np.flatnonzero(group)]
    share = np.asarray(rows @ target.astype(float)).ravel() / np.maximum(np.diff(rows.indptr), 1)
    observed = float(share.mean())
    return observed, observed / float(target.mean())


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--h5ad", required=True)
    ap.add_argument("--min-frac", type=float, default=0.05)
    ap.add_argument("--n-pcs", type=int, default=25)
    ap.add_argument("--n-neighbors", type=int, default=20)
    ap.add_argument("--leiden-resolution", type=float, default=2.0)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--out-coords", required=True)
    ap.add_argument("--out-shift", required=True)
    ap.add_argument("--out-plot", required=True)
    ap.add_argument("--out-report", required=True)
    ap.add_argument("--out-json", required=True)
    args = ap.parse_args()

    a = anndata.read_h5ad(args.h5ad)
    cl = str(a.obs["cell_line"].iloc[0])
    X = a.X.tocsr().astype(np.float32)
    n_umi = np.asarray(X.sum(axis=1)).ravel()
    keep = expressed_genes(X, a.obs["compound"].astype(str).to_numpy(), args.min_frac)
    X = X[:, keep]

    # log normalisation by size factor (Monocle: counts / size factor, log(x + 1))
    sf = n_umi / np.exp(np.mean(np.log(np.maximum(n_umi, 1))))
    X = sp.diags(1.0 / sf).dot(X).tocsr()
    X.data = np.log1p(X.data)
    # scale genes to unit variance without densifying; PCA centres implicitly
    mean = np.asarray(X.mean(axis=0)).ravel()
    sq = np.asarray(X.multiply(X).mean(axis=0)).ravel()
    sd = np.sqrt(np.maximum(sq - mean ** 2, 1e-12))
    X = X.dot(sp.diags(1.0 / sd)).tocsr()

    e = anndata.AnnData(X=X, obs=a.obs.copy())
    n_pcs = min(args.n_pcs, X.shape[1] - 1, e.n_obs - 1)
    sc.pp.pca(e, n_comps=n_pcs, zero_center=True, random_state=args.seed)
    pcs = e.obsm["X_pca"]
    # residual model ~log(n_umi) + replicate, removed from the PCs
    design = pd.get_dummies(e.obs["replicate"].astype(str), drop_first=True, dtype=float)
    design.insert(0, "log_umi", np.log(n_umi))
    design.insert(0, "intercept", 1.0)
    D = design.to_numpy()
    beta, *_ = np.linalg.lstsq(D, pcs, rcond=None)
    e.obsm["X_pca_resid"] = pcs - D[:, 1:] @ beta[1:]

    sc.pp.neighbors(e, n_neighbors=args.n_neighbors, use_rep="X_pca_resid", metric="cosine", random_state=args.seed)
    sc.tl.umap(e, min_dist=0.1, random_state=args.seed)
    sc.tl.leiden(e, resolution=args.leiden_resolution, flavor="igraph", n_iterations=2,
                 directed=False, random_state=args.seed, key_added="leiden")
    e.obs["class"] = classify(e.obs)

    o = e.obs.copy()
    o["umap1"], o["umap2"] = e.obsm["X_umap"][:, 0], e.obsm["X_umap"][:, 1]
    cols = [c for c in ["compound", "dose_nM", "replicate", "is_vehicle", "target", "class", "leiden",
                        "proliferation_index", "umap1", "umap2"] if c in o.columns]
    o[cols].assign(leiden=o.leiden.astype(str), compound=o.compound.astype(str)).to_parquet(args.out_coords)
    conn = sp.csr_matrix(e.obsp["distances"])  # csr_matrix whatever scanpy returns (newer versions give csr_array)
    conn.data = np.ones_like(conn.data)  # neighbour indicator, not distance

    info = {"cell_line": cl, "cells": int(e.n_obs), "expressed_genes": int(keep.sum()),
            "n_pcs": n_pcs, "n_clusters": int(o.leiden.nunique()),
            "embedding": "authors' settings: expressed genes, log, scaled, PCA, residual ~log(n_umi)+replicate, cosine UMAP"}

    veh_share = o[o.is_vehicle].leiden.value_counts(normalize=True).sort_values(ascending=False)
    territory = set(veh_share.index[: int(np.searchsorted(veh_share.cumsum().to_numpy(), 0.9) + 1)])
    o["outside_vehicle"] = ~o.leiden.isin(territory)
    shift = (o[~o.is_vehicle].groupby(["compound", "dose_nM"], observed=True)
             .agg(cells=("outside_vehicle", "size"), shifted_fraction=("outside_vehicle", "mean"),
                  cls=("class", "first")).reset_index().sort_values("shifted_fraction", ascending=False))
    shift.to_csv(args.out_shift, sep="\t", index=False)
    info["vehicle_territory_clusters"] = sorted(territory, key=lambda s: int(s))
    info["vehicle_cells_outside_territory"] = round(float(o[o.is_vehicle].outside_vehicle.mean()), 3)
    by_class = shift.groupby(["cls", "dose_nM"]).shifted_fraction.mean().unstack().round(3)

    comp = o.compound.astype(str)
    tri = comp.str.contains("Triamcinolone", case=False).to_numpy()
    if tri.any():
        main_cl = o.leiden[tri].value_counts().idxmax()
        in_cl = o.leiden.eq(main_cl).to_numpy()
        obs_share, enr = knn_enrichment(conn, tri, tri)
        _, enr_veh = knn_enrichment(conn, o.is_vehicle.to_numpy(), o.is_vehicle.to_numpy())
        info["triamcinolone"] = {
            "cells": int(tri.sum()), "main_cluster": str(main_cl),
            "share_of_its_cells_in_main_cluster": round(float(tri[in_cl].sum() / tri.sum()), 3),
            "share_of_cluster_that_is_triamcinolone": round(float(tri[in_cl].mean()), 3),
            "main_cluster_size": int(in_cl.sum()),
            "knn_share_triamcinolone_neighbours": round(obs_share, 4),
            "knn_enrichment": round(enr, 1), "knn_enrichment_vehicle_reference": round(enr_veh, 1)}
    tra = (o["class"].eq("Trametinib (MEK)") & (o.dose_nM >= 1000)).to_numpy()
    if tra.any():
        hsp = o["class"].eq("HSP90 inhibitor").to_numpy()
        s_hsp, e_hsp = knn_enrichment(conn, tra, hsp)
        s_tra, e_tra = knn_enrichment(conn, tra, tra)
        info["trametinib_1uM_and_up"] = {"cells": int(tra.sum()),
                                         "knn_share_hsp90_neighbours": round(s_hsp, 4), "knn_enrichment_hsp90": round(e_hsp, 1),
                                         "knn_enrichment_self": round(e_tra, 1)}
    hd = (o["class"].eq("HDAC inhibitor") & (o.dose_nM >= 10000)).to_numpy()
    if hd.any():
        info["hdac_10uM_knn_enrichment_self"] = round(knn_enrichment(conn, hd, hd)[1], 1)
    with open(args.out_json, "w") as fh:
        json.dump(info, fh, indent=1, default=str)

    colors = {"Vehicle": "#999999", "other": "#e6e6e6", "HDAC inhibitor": "#1f3b99", "HSP90 inhibitor": "#8e44ad",
              "Trametinib (MEK)": "#d62728", "Triamcinolone (GR agonist)": "#2ca02c"}
    fig, ax = plt.subplots(2, 3, figsize=(18, 11))
    ax = ax.ravel()
    for c in ["other", "Vehicle", "HDAC inhibitor", "HSP90 inhibitor", "Trametinib (MEK)", "Triamcinolone (GR agonist)"]:
        s = o[o["class"] == c]
        ax[0].scatter(s.umap1, s.umap2, s=1 if c in ("other", "HDAC inhibitor") else 3, c=colors[c],
                      label=f"{c} ({len(s)})", rasterized=True)
    ax[0].legend(markerscale=6, fontsize=8); ax[0].set_title(f"{cl}: compound class (authors' embedding settings)")
    hdm = o["class"].eq("HDAC inhibitor")
    ax[1].scatter(o.umap1, o.umap2, s=1, c="#e6e6e6", rasterized=True)
    sca = ax[1].scatter(o[hdm].umap1, o[hdm].umap2, s=1, c=np.log10(o[hdm].dose_nM), cmap="viridis", rasterized=True)
    fig.colorbar(sca, ax=ax[1], label="log10 dose (nM)"); ax[1].set_title("HDAC inhibitors by dose")
    ax[2].scatter(o.umap1, o.umap2, s=1, c="#e6e6e6", rasterized=True)
    ax[2].scatter(o[tri].umap1, o[tri].umap2, s=3, c="#2ca02c", rasterized=True, label="triamcinolone")
    trm = o["class"].eq("Trametinib (MEK)") & (o.dose_nM >= 1000)
    hsm = o["class"].eq("HSP90 inhibitor")
    ax[2].scatter(o[hsm].umap1, o[hsm].umap2, s=3, c="#8e44ad", rasterized=True, label="HSP90 inhibitors")
    ax[2].scatter(o[trm].umap1, o[trm].umap2, s=3, c="#d62728", rasterized=True, label="trametinib >= 1 uM")
    ax[2].legend(markerscale=4, fontsize=8); ax[2].set_title("Small responses checked against the paper")
    if "proliferation_index" in o.columns:
        sp_ = ax[3].scatter(o.umap1, o.umap2, s=1, c=o.proliferation_index, cmap="magma", rasterized=True)
        fig.colorbar(sp_, ax=ax[3], label="proliferation index"); ax[3].set_title("Proliferation index")
    for lab in o.leiden.astype(str).unique():
        s = o[o.leiden.astype(str) == lab]
        ax[4].scatter(s.umap1, s.umap2, s=1, rasterized=True)
        ax[4].text(s.umap1.median(), s.umap2.median(), lab, fontsize=6, weight="bold")
    ax[4].set_title(f"Leiden clusters on residual PCs ({info['n_clusters']})")
    top = shift.head(20).iloc[::-1]
    ax[5].barh([f"{c[:28]} {d:g}" for c, d in zip(top.compound, top.dose_nM)], top.shifted_fraction,
               color=[colors.get(c, "#777777") for c in top.cls])
    ax[5].set(xlabel="fraction of cells outside vehicle territory", title="Most shifted compound-doses")
    ax[5].tick_params(axis="y", labelsize=7)
    for x in ax[:5]:
        x.set_xticks([]); x.set_yticks([])
    fig.tight_layout(); fig.savefig(args.out_plot, dpi=120); plt.close(fig)

    L = [f"# Sanity-check embedding: {cl}", "",
         f"{info['cells']} cells, {info['expressed_genes']} expressed genes (> {args.min_frac:.0%} of cells in some compound), "
         f"{n_pcs} PCs after removing ~log(n_umi) + replicate, {info['n_clusters']} Leiden clusters.",
         f"Vehicle territory: clusters {', '.join(info['vehicle_territory_clusters'])}; "
         f"{info['vehicle_cells_outside_territory']:.1%} of vehicle cells fall outside it.", ""]
    if "triamcinolone" in info:
        t = info["triamcinolone"]
        L += ["## Triamcinolone acetonide (paper: a distinct A549 cluster, 95% triamcinolone)", "",
              f"- kNN enrichment: its cells' neighbours are triamcinolone cells {t['knn_share_triamcinolone_neighbours']:.1%} of the time, "
              f"**{t['knn_enrichment']}x** chance (vehicle reference: {t['knn_enrichment_vehicle_reference']}x).",
              f"- Main cluster {t['main_cluster']} ({t['main_cluster_size']} cells) holds {t['share_of_its_cells_in_main_cluster']:.0%} "
              f"of triamcinolone cells and is {t['share_of_cluster_that_is_triamcinolone']:.0%} triamcinolone.", ""]
    L += ["## Shifted fraction by class and dose (paper: HDAC inhibitors the most prominent response)", "",
          by_class.to_markdown(), "", "## Top 20 compound-doses by shifted fraction", ""]
    L += [f"- {r.compound} | {r.dose_nM:g} nM ({r.cls}): {r.shifted_fraction:.0%} of {r.cells} cells"
          for r in shift.head(20).itertuples()]
    if "trametinib_1uM_and_up" in info:
        t = info["trametinib_1uM_and_up"]
        L += ["", "## Trametinib at 1 uM and above (paper: near HSP90 inhibitors in A549 and K562)", "",
              f"- HSP90-inhibitor cells make up {t['knn_share_hsp90_neighbours']:.1%} of its neighbours, "
              f"**{t['knn_enrichment_hsp90']}x** chance; self-enrichment {t['knn_enrichment_self']}x."]
    if "hdac_10uM_knn_enrichment_self" in info:
        L.append(f"- Reference: HDAC inhibitors at 10 uM self-enrichment {info['hdac_10uM_knn_enrichment_self']}x.")
    with open(args.out_report, "w") as fh:
        fh.write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
