#!/usr/bin/env python
"""Inspect an .h5ad file's metadata and count type without loading the full matrix.

Reads obs, var, uns and the HDF5 layout directly, then samples a few thousand
cells from X, raw/X and each layer to decide whether they hold raw counts.

Outputs (in --outdir):
  report.txt        human-readable summary
  summary.json      the same facts, machine-readable
  obs.parquet       full cell metadata (small; safe to copy to a laptop)
  var.parquet       full gene metadata
  conditions.tsv    cells per cell line x compound x dose x replicate
                    (empty with a note if those columns cannot be guessed)

Usage:
  python inspect_h5ad.py --h5ad sciplex3.h5ad --outdir results/00_inspect/sciplex3_raw/ [--n-sample 5000]
"""
import argparse
import json
import re
import sys
from pathlib import Path

import anndata
import h5py
import numpy as np
import pandas as pd

try:  # anndata >= 0.11
    from anndata.io import read_elem, sparse_dataset
except ImportError:  # anndata 0.10
    from anndata.experimental import read_elem, sparse_dataset

CELL_LINES = ["A549", "K562", "MCF7"]


def as_text(s):
    """Column as plain Python strings with missing values dropped.

    pandas 3 keeps missing values as NaN under astype(str), so drop them first.
    """
    return s.dropna().map(str)
SMILES_RE = re.compile(r"^[A-Za-z0-9@+\-\[\]\(\)=#\\/%.]+$")


def h5_tree(f):
    """Top two levels of the HDF5 layout, with dataset shapes."""
    lines = []

    def visit(name, obj):
        if name.count("/") > 1:
            return
        if isinstance(obj, h5py.Dataset):
            lines.append(f"  {name}  dataset {obj.shape} {obj.dtype}")
        else:
            enc = obj.attrs.get("encoding-type", "")
            shape = obj.attrs.get("shape", "")
            lines.append(f"  {name}/  group {enc} {tuple(int(s) for s in shape) if len(shape) else ''}")

    f.visititems(visit)
    return lines


def sample_matrix(f, key, n_sample, rng):
    """Sample rows of a dense or sparse matrix element (current AnnData layout)."""
    elem = f[key]
    if isinstance(elem, h5py.Group):
        enc = elem.attrs.get("encoding-type", "unknown")
        mat = sparse_dataset(elem)
    else:
        enc, mat = "array", elem
    n_rows, n_cols = mat.shape
    idx = np.sort(rng.choice(n_rows, size=min(n_sample, n_rows), replace=False))
    return describe_rows(mat[idx], key, enc, (n_rows, n_cols))


def describe_rows(sub, key, enc, shape):
    """Summarise sampled rows (sparse or dense) to judge whether they are raw counts."""
    n_rows, n_cols = shape
    idx = range(sub.shape[0])
    if hasattr(sub, "tocsr"):
        sub = sub.tocsr()
        vals = sub.data
        row_sums = np.asarray(sub.sum(axis=1)).ravel()
        nnz_per_row = np.diff(sub.indptr)
        dtype = str(vals.dtype)
    else:
        dense = np.asarray(sub)
        vals = dense[dense != 0]
        row_sums = dense.sum(axis=1)
        nnz_per_row = (dense != 0).sum(axis=1)
        dtype = str(dense.dtype)

    vals = np.asarray(vals, dtype=np.float64)
    is_int = bool(np.all(np.mod(vals, 1) == 0)) if vals.size else None
    out = {
        "key": key,
        "encoding": str(enc),
        "shape": [int(n_rows), int(n_cols)],
        "dtype": dtype,
        "n_cells_sampled": int(len(idx)),
        "all_nonzero_values_integer": is_int,
        "min_nonzero": float(vals.min()) if vals.size else None,
        "max_value": float(vals.max()) if vals.size else None,
        "has_negative": bool((vals < 0).any()) if vals.size else None,
        "row_sum_median": float(np.median(row_sums)),
        "row_sum_min": float(np.min(row_sums)),
        "row_sum_max": float(np.max(row_sums)),
        "row_sums_near_constant": bool(np.std(row_sums) / max(np.mean(row_sums), 1e-9) < 0.01),
        "nnz_per_cell_median": float(np.median(nnz_per_row)) if nnz_per_row is not None else None,
    }
    if is_int and not out["has_negative"]:
        out["verdict"] = "looks like raw counts"
    elif out["row_sums_near_constant"]:
        out["verdict"] = "looks like library-size normalized (not log)"
    elif vals.size and out["max_value"] < 20 and not out["has_negative"]:
        out["verdict"] = "looks like log-normalized"
    elif out["has_negative"]:
        out["verdict"] = "has negatives: scaled or residuals"
    else:
        out["verdict"] = "unclear"
    return out


def describe_column(s, max_levels=12):
    n_unique = int(s.nunique(dropna=True))
    d = {
        "dtype": str(s.dtype),
        "n_unique": n_unique,
        "n_missing": int(s.isna().sum()),
    }
    if n_unique <= max_levels:
        d["levels"] = {str(k): int(v) for k, v in s.value_counts(dropna=False).items()}
    else:
        d["examples"] = [str(x) for x in s.dropna().unique()[:6]]
    if pd.api.types.is_numeric_dtype(s) and n_unique > 0:
        d["range"] = [float(s.min()), float(s.max())]
    return d


def is_text(s):
    """True for object, string (pandas 3 default) or categorical columns."""
    return (pd.api.types.is_object_dtype(s) or pd.api.types.is_string_dtype(s)
            or isinstance(s.dtype, pd.CategoricalDtype))


def guess_roles(obs):
    """Heuristic guesses for which obs columns hold each piece of design metadata."""
    roles = {}
    lower = {c: c.lower() for c in obs.columns}

    def first(pred):
        return [c for c in obs.columns if pred(c)]

    roles["cell_line"] = first(
        lambda c: as_text(obs[c]).isin(CELL_LINES).mean() > 0.5
        or any(k in lower[c] for k in ["cell_line", "cell_type", "cellline"])
    )
    roles["compound"] = first(
        lambda c: any(k in lower[c] for k in ["product_name", "compound", "drug", "perturbation", "treatment", "condition"])
    )
    roles["dose"] = first(lambda c: "dose" in lower[c] or "concentration" in lower[c])
    roles["replicate"] = first(lambda c: "replicate" in lower[c] or lower[c] in {"rep", "batch"})
    roles["plate_well"] = first(lambda c: any(k in lower[c] for k in ["plate", "well", "culture"]))
    roles["time"] = first(lambda c: "time" in lower[c] or "hour" in lower[c])
    roles["target_pathway"] = first(lambda c: any(k in lower[c] for k in ["target", "pathway", "moa", "mechanism"]))
    roles["proliferation"] = first(lambda c: any(k in lower[c] for k in ["prolif", "g2m", "s_score", "phase"]))
    roles["qc"] = first(lambda c: any(k in lower[c] for k in ["umi", "n_counts", "n_genes", "total_counts", "mito", "hash", "top_to_second"]))

    smiles_cols = []
    for c in obs.columns:
        if "smiles" in lower[c]:
            smiles_cols.append(c)
            continue
        if is_text(obs[c]):
            vals = pd.Series(as_text(obs[c]).unique()[:200], dtype=object)
            if vals.empty:
                continue
            hits = (vals.str.len().gt(8)
                    & vals.map(lambda v: bool(SMILES_RE.match(v)))
                    & vals.str.contains(r"[=\(]", na=False))
            if hits.mean() > 0.5:
                smiles_cols.append(c)
    roles["smiles"] = smiles_cols
    return roles


def find_smiles_in_uns(uns, path="uns"):
    hits = []
    if isinstance(uns, dict):
        for k, v in uns.items():
            if "smiles" in str(k).lower():
                hits.append(f"{path}/{k}")
            hits += find_smiles_in_uns(v, f"{path}/{k}")
    elif isinstance(uns, pd.DataFrame):
        hits += [f"{path}[{c}]" for c in uns.columns if "smiles" in str(c).lower()]
    return hits


def summarise_uns(uns, depth=0):
    if not isinstance(uns, dict) or depth > 2:
        if isinstance(uns, pd.DataFrame):
            return f"DataFrame {uns.shape}, cols={list(uns.columns)[:10]}"
        if isinstance(uns, np.ndarray):
            return f"array {uns.shape} {uns.dtype}"
        return type(uns).__name__
    return {k: summarise_uns(v, depth + 1) for k, v in uns.items()}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--h5ad", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--n-sample", type=int, default=5000)
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()

    path = Path(args.h5ad)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(args.seed)
    summary = {"file": str(path), "size_gb": round(path.stat().st_size / 1e9, 2)}
    report = [f"# {path.name}  ({summary['size_gb']} GB)", ""]

    with h5py.File(path, "r") as f:
        report += ["## HDF5 layout"] + h5_tree(f) + [""]

        obs = read_elem(f["obs"])
        var = read_elem(f["var"])
        uns = read_elem(f["uns"]) if "uns" in f else {}
        # Files written by AnnData < 0.7 store obs/var as HDF5 compound datasets,
        # which read_elem returns as plain arrays. AnnData's own reader still
        # understands that layout in backed mode (matrix stays on disk).
        legacy = not (isinstance(obs, pd.DataFrame) and isinstance(var, pd.DataFrame))
        summary["legacy_anndata_layout"] = legacy
        if legacy:
            report.append("NOTE: legacy (pre-0.7) AnnData layout; read with anndata backed mode")
            report.append("")
            backed = anndata.read_h5ad(path, backed="r")
            obs, var = backed.obs.copy(), backed.var.copy()
            uns = dict(backed.uns)
        summary["n_obs"], summary["n_vars"] = int(obs.shape[0]), int(var.shape[0])
        summary["obsm_keys"] = list(f["obsm"].keys()) if "obsm" in f else []
        summary["layers"] = list(f["layers"].keys()) if "layers" in f else []
        summary["has_raw"] = "raw" in f

        # Count type
        mats = ["X"] + [f"layers/{k}" for k in summary["layers"]]
        if summary["has_raw"] and "X" in f["raw"]:
            mats.append("raw/X")
        summary["matrices"] = {}
        report.append("## Matrices (sampled cells)")
        for key in mats:
            try:
                if legacy:
                    src = backed.X if key == "X" else (backed.raw.X if key == "raw/X" else backed.layers[key.split("/", 1)[1]])
                    shape = src.shape
                    idx = np.sort(rng.choice(shape[0], size=min(args.n_sample, shape[0]), replace=False))
                    m = describe_rows(src[idx], key, "legacy", shape)
                else:
                    m = sample_matrix(f, key, args.n_sample, rng)
            except Exception as e:  # keep going if one element is odd
                m = {"key": key, "error": repr(e)}
            summary["matrices"][key] = m
            report.append(f"- {key}: " + json.dumps(m))
        report.append("")

    # Genes
    report.append("## var (genes)")
    report.append(f"n_vars = {var.shape[0]}; columns = {list(var.columns)}")
    report.append(f"first var_names: {list(var.index[:8])}")
    ens_frac = float(pd.Series(var.index).astype(str).str.startswith("ENSG").mean())
    summary["var_index_ensembl_fraction"] = ens_frac
    summary["var_columns"] = list(var.columns)
    report.append(f"fraction of var_names starting with ENSG: {ens_frac:.2f}")
    report.append(f"likely {'full gene set' if var.shape[0] > 15000 else 'subset (HVGs?)'} based on n_vars")
    report.append("")

    # Cell metadata
    report.append("## obs columns")
    summary["obs_columns"] = {}
    for c in obs.columns:
        d = describe_column(obs[c])
        summary["obs_columns"][c] = d
        report.append(f"- {c}: {json.dumps(d)}")
    report.append("")

    roles = guess_roles(obs)
    summary["guessed_roles"] = roles
    report.append("## Guessed column roles (verify by eye)")
    report += [f"- {k}: {v}" for k, v in roles.items()]
    report.append("")

    # uns
    summary["uns_structure"] = summarise_uns(uns)
    summary["uns_smiles_hits"] = find_smiles_in_uns(uns)
    report.append("## uns")
    report.append(json.dumps(summary["uns_structure"], indent=1, default=str)[:4000])
    report.append(f"SMILES-like keys in uns: {summary['uns_smiles_hits']}")
    report.append("")

    # Per-condition design table, if roles are unambiguous enough
    design_cols = [roles[r][0] for r in ["cell_line", "compound", "dose", "replicate"] if roles[r]]
    if len(design_cols) >= 2:
        cond = obs.groupby(design_cols, observed=True, dropna=False).size().rename("n_cells").reset_index()
        cond.to_csv(outdir / "conditions.tsv", sep="\t", index=False)
        report.append(f"## Conditions grouped by {design_cols}")
        report.append(f"n groups = {len(cond)}; cells per group median = {cond.n_cells.median():.0f}, "
                      f"min = {cond.n_cells.min()}, max = {cond.n_cells.max()}")
        if roles["cell_line"]:
            cl = roles["cell_line"][0]
            for line in CELL_LINES:
                sub = obs[obs[cl].astype(object).map(str).eq(line)]
                if len(sub) == 0:
                    continue
                msg = f"- {line}: {len(sub)} cells"
                if roles["compound"]:
                    msg += f", {sub[roles['compound'][0]].nunique()} distinct values in {roles['compound'][0]}"
                if roles["dose"]:
                    msg += f", doses = {sorted(sub[roles['dose'][0]].dropna().unique().tolist())}"
                report.append(msg)
        report.append("")
    else:
        (outdir / "conditions.tsv").write_text(
            "# design columns could not be guessed; see report.txt\n")

    # Vehicle and HDAC labels as a quick sanity check of compound naming
    if roles["compound"]:
        names = pd.Series(as_text(obs[roles["compound"][0]]).unique(), dtype=object)
        report.append("## Compound naming checks")
        report.append(f"vehicle-like labels: {names[names.str.contains('vehicle|dmso|control|ethanol', case=False, na=False)].tolist()}")
        for probe in ["vorinostat", "SAHA", "trametinib", "triamcinolone", "bosutinib", "dexamethasone"]:
            report.append(f"'{probe}' matches: {names[names.str.contains(probe, case=False, na=False)].tolist()}")
        report.append("")

    for df, name in [(obs, "obs.parquet"), (var, "var.parquet")]:
        out = df.copy()
        for c in out.columns:  # parquet dislikes mixed object columns
            if pd.api.types.is_object_dtype(out[c]):
                out[c] = out[c].astype(str)
        out.to_parquet(outdir / name)

    (outdir / "report.txt").write_text("\n".join(report))
    (outdir / "summary.json").write_text(json.dumps(summary, indent=1, default=str))
    print("\n".join(report))


if __name__ == "__main__":
    sys.exit(main())
