#!/usr/bin/env python
"""Extract one cell line from a sci-Plex .h5ad with harmonized metadata.

Reads the source in backed mode (works for current and legacy AnnData layouts)
and pulls the selected rows in chunks, so the full matrix is never in memory.

Harmonized obs columns written for every dataset:
  cell_line, compound, compound_raw, dose_nM, replicate, is_vehicle, condition
plus any columns listed in --keep-obs that exist in the source.

Usage:
  python subset_cell_line.py --h5ad data/raw/sciplex3_raw.h5ad --cell-line A549 \
      --col-cell-line cell_type --col-compound product_name --col-dose dose \
      --col-replicate replicate --vehicle-label Vehicle --dose-to-nM 1 \
      --keep-obs g1s_score g2m_score --out-h5ad cells.h5ad --out-summary cells_per_condition.tsv
"""
import argparse
import json

import anndata
import numpy as np
import pandas as pd
import scipy.sparse as sp


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--h5ad", required=True)
    ap.add_argument("--cell-line", required=True)
    ap.add_argument("--col-cell-line", required=True)
    ap.add_argument("--col-compound", required=True)
    ap.add_argument("--col-dose", required=True)
    ap.add_argument("--col-replicate", default="null")
    ap.add_argument("--vehicle-label", required=True)
    ap.add_argument("--dose-to-nM", type=float, default=1.0)
    ap.add_argument("--keep-obs", nargs="*", default=[])
    ap.add_argument("--chunk-size", type=int, default=20000)
    ap.add_argument("--out-h5ad", required=True)
    ap.add_argument("--out-summary", required=True)
    ap.add_argument("--out-json", required=True)
    args = ap.parse_args()

    src = anndata.read_h5ad(args.h5ad, backed="r")
    obs = src.obs
    cell_line = obs[args.col_cell_line].astype(object).map(str)
    idx = np.flatnonzero((cell_line == args.cell_line).to_numpy())
    if idx.size == 0:
        raise SystemExit(f"no cells with {args.col_cell_line} == {args.cell_line}")
    print(f"{args.cell_line}: {idx.size} of {src.n_obs} cells")

    # Pull rows in sorted chunks; backed sparse matrices need sorted indices.
    blocks = []
    for start in range(0, idx.size, args.chunk_size):
        rows = idx[start:start + args.chunk_size]
        block = src.X[rows]
        block = sp.csr_matrix(block) if not sp.issparse(block) else block.tocsr()
        blocks.append(block.astype(np.float32))
        print(f"  read rows {start}-{start + rows.size}")
    X = sp.vstack(blocks, format="csr")

    sub = obs.iloc[idx]
    compound_raw = sub[args.col_compound].astype(object).map(lambda v: "" if pd.isna(v) else str(v))
    compound = compound_raw.str.strip().str.replace(r"\s+", " ", regex=True)
    dose = pd.to_numeric(sub[args.col_dose].astype(object), errors="coerce") * args.dose_to_nM
    is_vehicle = (compound == args.vehicle_label) | (dose == 0)
    dose = dose.where(~is_vehicle, 0.0)
    if args.col_replicate and args.col_replicate != "null":
        replicate = sub[args.col_replicate].astype(object).map(str)
    else:
        replicate = pd.Series("rep1", index=sub.index)

    new_obs = pd.DataFrame({
        "cell_line": args.cell_line,
        "compound": compound.where(~is_vehicle, "Vehicle"),
        "compound_raw": compound_raw,
        "dose_nM": dose.astype(float),
        "replicate": replicate,
        "is_vehicle": is_vehicle.to_numpy(),
    }, index=sub.index.astype(str))
    new_obs["condition"] = (new_obs["compound"] + "|" + new_obs["dose_nM"].map("{:g}".format)
                            + "|" + new_obs["replicate"])
    kept = [c for c in args.keep_obs if c in sub.columns]
    for c in kept:
        col = sub[c]
        new_obs[c] = col.to_numpy() if pd.api.types.is_numeric_dtype(col) else col.astype(object).map(str).to_numpy()
    missing_dose = int(new_obs["dose_nM"].isna().sum())
    for c in ["cell_line", "compound", "replicate", "condition"]:
        new_obs[c] = new_obs[c].astype("category")

    var = src.var.copy()
    var.index = var.index.astype(str)
    out = anndata.AnnData(X=X, obs=new_obs, var=var)
    out.uns["source"] = {"file": args.h5ad, "cell_line": args.cell_line, "dose_unit": "nM"}
    out.write_h5ad(args.out_h5ad, compression="gzip")

    summary = (new_obs.groupby(["compound", "dose_nM", "replicate"], observed=True)
               .size().rename("n_cells").reset_index())
    summary.to_csv(args.out_summary, sep="\t", index=False)
    info = {
        "cell_line": args.cell_line,
        "n_cells": int(out.n_obs),
        "n_genes": int(out.n_vars),
        "n_compounds_excl_vehicle": int(new_obs.loc[~new_obs.is_vehicle, "compound"].nunique()),
        "doses_nM": sorted(new_obs["dose_nM"].dropna().unique().tolist()),
        "replicates": sorted(new_obs["replicate"].unique().tolist()),
        "n_vehicle_cells": int(new_obs["is_vehicle"].sum()),
        "n_missing_dose": missing_dose,
        "kept_obs": kept,
        "matrix_all_integer": bool(np.all(np.mod(X.data[:1_000_000], 1) == 0)),
    }
    with open(args.out_json, "w") as fh:
        json.dump(info, fh, indent=1)
    print(json.dumps(info, indent=1))


if __name__ == "__main__":
    main()
