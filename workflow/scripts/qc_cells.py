#!/usr/bin/env python
"""Cell-level QC for one cell line: metrics, filters, report and plots.

Metrics per cell: total counts (UMIs), detected genes, percent mitochondrial
counts (genes starting with MT-). Filters, all from the config:
  pct_mito <= cap, where the cap is either a fixed percent or, with
    max_pct_mito = auto, median + mito_n_mads * MAD of this cell line
    (MAD scaled by 1.4826 to match a standard deviation for normal data),
  n_genes >= min_genes,
  total counts <= the max_counts_quantile of this cell line (doublet guard).

Outputs: filtered .h5ad, per-cell metrics, per-condition before/after table,
a markdown report and a PNG of the distributions with thresholds drawn.
"""
import argparse
import json

import anndata
import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402


def quantiles(x, qs=(0.01, 0.05, 0.25, 0.5, 0.75, 0.95, 0.99)):
    return {f"q{int(q * 100):02d}": round(float(np.quantile(x, q)), 2) for q in qs}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--h5ad", required=True)
    ap.add_argument("--max-pct-mito", required=True, help="a percent, or 'auto' for a MAD-based cap")
    ap.add_argument("--mito-n-mads", type=float, default=3.0)
    ap.add_argument("--max-counts-quantile", type=float, required=True)
    ap.add_argument("--min-genes", type=int, required=True)
    ap.add_argument("--min-cells-per-condition", type=int, required=True)
    ap.add_argument("--apply-filters", default="false",
                    help="true: drop failing cells; false: keep all cells and only report (authors' processing)")
    ap.add_argument("--out-h5ad", required=True)
    ap.add_argument("--out-metrics", required=True)
    ap.add_argument("--out-conditions", required=True)
    ap.add_argument("--out-report", required=True)
    ap.add_argument("--out-plot", required=True)
    ap.add_argument("--out-json", required=True)
    args = ap.parse_args()

    adata = anndata.read_h5ad(args.h5ad)
    X = adata.X.tocsr()
    cl = str(adata.obs["cell_line"].iloc[0])
    mt = np.asarray(adata.var_names.str.upper().str.startswith("MT-"), dtype=bool)

    n_counts = np.asarray(X.sum(axis=1)).ravel()
    n_genes = np.diff(X.indptr)
    mito = np.asarray(X[:, mt].sum(axis=1)).ravel() if mt.any() else np.zeros(adata.n_obs)
    pct_mito = np.divide(mito, n_counts, out=np.zeros_like(n_counts, dtype=float), where=n_counts > 0) * 100
    count_cap = float(np.quantile(n_counts, args.max_counts_quantile))
    if str(args.max_pct_mito).lower() in {"auto", "none", "null"}:
        med = float(np.median(pct_mito))
        mad = float(np.median(np.abs(pct_mito - med))) * 1.4826
        mito_cap = min(med + args.mito_n_mads * mad, 100.0)
        mito_rule = f"median {med:.1f} + {args.mito_n_mads:g} x MAD {mad:.1f}"
    else:
        mito_cap = float(args.max_pct_mito)
        mito_rule = "fixed"

    m = adata.obs[["compound", "dose_nM", "replicate", "is_vehicle"]].copy()
    m["n_counts"], m["n_genes"], m["pct_mito"] = n_counts, n_genes, pct_mito
    m["fail_mito"] = pct_mito > mito_cap
    m["fail_genes"] = n_genes < args.min_genes
    m["fail_counts"] = n_counts > count_cap
    m["would_pass"] = ~(m.fail_mito | m.fail_genes | m.fail_counts)
    apply = str(args.apply_filters).lower() in {"true", "1", "yes"}
    m["pass_qc"] = m["would_pass"] if apply else True
    m.to_parquet(args.out_metrics)

    # Per-condition before/after
    g = m.groupby(["compound", "dose_nM", "replicate"], observed=True)
    cond = pd.DataFrame({"n_before": g.size(), "n_after": g["pass_qc"].sum(),
                         "median_counts": g["n_counts"].median(),
                         "median_pct_mito": g["pct_mito"].median()}).reset_index()
    cond["frac_kept"] = cond.n_after / cond.n_before
    cond["below_min_cells"] = cond.n_after < args.min_cells_per_condition
    # Replicate balance: ratio of the larger to the smaller replicate after QC
    wide = cond.pivot_table(index=["compound", "dose_nM"], columns="replicate",
                            values="n_after", observed=True)
    if wide.shape[1] >= 2:
        ratio = wide.max(axis=1) / wide.min(axis=1).clip(lower=1)
        cond = cond.merge(ratio.rename("replicate_ratio").reset_index(), on=["compound", "dose_nM"], how="left")
    else:
        cond["replicate_ratio"] = np.nan
    cond.to_csv(args.out_conditions, sep="\t", index=False)

    kept = adata[m["pass_qc"].to_numpy()].copy()
    for name, val in [("n_counts", n_counts), ("n_genes", n_genes), ("pct_mito", pct_mito)]:
        kept.obs[name] = val[m["pass_qc"].to_numpy()]
    kept.uns["qc"] = {"filters_applied": apply, "mito_cap": mito_cap, "mito_rule": mito_rule, "count_cap": count_cap,
                      "min_genes": args.min_genes}
    kept.write_h5ad(args.out_h5ad, compression="gzip")

    # Plots
    fig, ax = plt.subplots(1, 4, figsize=(18, 4))
    ax[0].hist(np.log10(n_counts + 1), bins=80, color="#4C72B0")
    ax[0].axvline(np.log10(count_cap), color="red", ls="--", label=f"cap {count_cap:.0f}")
    ax[0].set(xlabel="log10 UMIs per cell", ylabel="cells", title="Counts"); ax[0].legend()
    ax[1].hist(n_genes, bins=80, color="#55A868")
    ax[1].axvline(args.min_genes, color="red", ls="--", label=f"min {args.min_genes}")
    ax[1].set(xlabel="genes detected", title="Genes"); ax[1].legend()
    ax[2].hist(pct_mito, bins=80, color="#C44E52")
    ax[2].axvline(mito_cap, color="red", ls="--", label=f"max {mito_cap:.1f}%")
    ax[2].set(xlabel="% mitochondrial counts", title="Mitochondrial"); ax[2].legend()
    sc = ax[3].scatter(n_counts, n_genes, c=pct_mito, s=1, cmap="viridis", vmax=max(mito_cap, 1),
                       rasterized=True)
    ax[3].set(xscale="log", yscale="log", xlabel="UMIs", ylabel="genes", title="Counts vs genes")
    fig.colorbar(sc, ax=ax[3], label="% mito")
    fig.suptitle(f"{cl}: cell QC ({adata.n_obs} cells before, {kept.n_obs} after)")
    fig.tight_layout(); fig.savefig(args.out_plot, dpi=130); plt.close(fig)

    # Report
    veh = m[m.is_vehicle]
    thin = cond[cond.below_min_cells & ~cond.compound.eq("Vehicle")]
    unbalanced = cond.drop_duplicates(["compound", "dose_nM"])
    unbalanced = unbalanced[unbalanced.replicate_ratio > 3].sort_values("replicate_ratio", ascending=False)
    summary = {
        "cell_line": cl, "filters_applied": apply, "n_before": int(adata.n_obs), "n_after": int(kept.n_obs),
        "n_would_pass_filters": int(m.would_pass.sum()),
        "frac_kept": round(kept.n_obs / adata.n_obs, 4),
        "mt_genes_found": int(mt.sum()), "count_cap": round(count_cap, 1),
        "mito_cap": round(mito_cap, 2), "mito_rule": mito_rule,
        "removed_by": {"mito": int(m.fail_mito.sum()), "genes": int(m.fail_genes.sum()),
                       "counts": int(m.fail_counts.sum())},
        "n_counts": quantiles(n_counts), "n_genes": quantiles(n_genes), "pct_mito": quantiles(pct_mito),
        "vehicle_cells_after": int(veh.pass_qc.sum()),
        "n_conditions": int(len(cond)), "n_conditions_below_min": int(len(thin)),
        "n_compound_doses_replicate_ratio_gt3": int(len(unbalanced)),
    }
    with open(args.out_json, "w") as fh:
        json.dump(summary, fh, indent=1)

    L = [f"# Cell QC: {cl}", "",
         f"Cells: {adata.n_obs} before, {kept.n_obs} after ({summary['frac_kept']:.1%} kept).",
         ("Filters **applied**." if apply else
          f"Filters **not applied** (default, matching the authors, who filtered on hash quality only). "
          f"Applying them would keep {int(m.would_pass.sum())} cells ({m.would_pass.mean():.1%})."),
         f"Mitochondrial genes found: {mt.sum()} (names starting with MT-).", "",
         "## Thresholds" + ("" if apply else " (reported, not applied)"), "",
         f"- % mitochondrial counts <= {mito_cap:.1f} ({mito_rule}): removes {m.fail_mito.sum()} cells",
         f"- genes detected >= {args.min_genes}: removes {m.fail_genes.sum()} cells",
         f"- UMIs <= {count_cap:.0f} (the {args.max_counts_quantile:.0%} quantile): removes {m.fail_counts.sum()} cells",
         "",
         "Cells can fail more than one filter, so the numbers above can overlap.", "",
         "## Distributions (before filtering)", "",
         "| metric | " + " | ".join(summary["n_counts"]) + " |",
         "|---|" + "---|" * len(summary["n_counts"])]
    for k in ["n_counts", "n_genes", "pct_mito"]:
        L.append(f"| {k} | " + " | ".join(str(v) for v in summary[k].values()) + " |")
    L += ["", "## Vehicle", "",
          f"{veh.pass_qc.sum()} vehicle cells kept of {len(veh)}; "
          + ", ".join(f"{r}: {int(n)}" for r, n in veh[veh.pass_qc].groupby("replicate", observed=True).size().items()),
          "", f"## Conditions below {args.min_cells_per_condition} cells after QC ({len(thin)})", ""]
    L += [f"- {r.compound} | {r.dose_nM:g} nM | {r.replicate}: {int(r.n_after)} cells"
          for r in thin.sort_values("n_after").head(40).itertuples()] or ["none"]
    if len(thin) > 40:
        L.append(f"- ... and {len(thin) - 40} more (see the conditions table)")
    L += ["", f"## Compound-dose pairs where one replicate has over 3x the cells of the other ({len(unbalanced)})", ""]
    L += [f"- {r.compound} | {r.dose_nM:g} nM: ratio {r.replicate_ratio:.1f}" for r in unbalanced.head(40).itertuples()] or ["none"]
    if len(unbalanced) > 40:
        L.append(f"- ... and {len(unbalanced) - 40} more (see the conditions table)")
    L += ["", "## Retention by dose (all compounds except vehicle)", ""]
    bydose = cond[~cond.compound.eq("Vehicle")].groupby("dose_nM").agg(
        n_before=("n_before", "sum"), n_after=("n_after", "sum"), median_cells=("n_after", "median"))
    L += ["| dose (nM) | cells before | cells after | median cells per condition |", "|---|---|---|---|"]
    L += [f"| {d:g} | {int(r.n_before)} | {int(r.n_after)} | {r.median_cells:.0f} |" for d, r in bydose.iterrows()]
    with open(args.out_report, "w") as fh:
        fh.write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
