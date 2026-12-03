#!/usr/bin/env python
"""Stress-programme scores per compound and dose, and their link to viability.

For each well: counts summed over its cells, log2 CPM. For each programme (config
`stress_programs`), each gene is standardised against the vehicle wells and the
programme score is the mean z over its expressed genes. A compound-dose's score is
the mean over its wells (one per replicate).

Null: every pairing of one vehicle well per replicate, standardised against the
remaining vehicle wells, as a compound-dose is against all of them. A programme is
activated at a dose when its score lies beyond every null pair in the programme's
expected direction (up for stress responses, down for proliferation).

Each compound-dose also carries its viability (cells per well relative to vehicle,
from the viability step) and transcriptional shift (from the embedding step), so the
link between programmes and viability can be read off directly.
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


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--h5ad", required=True)
    ap.add_argument("--plate-map", default="")
    ap.add_argument("--well-counts", required=True)
    ap.add_argument("--embedding-shift", required=True)
    ap.add_argument("--programs-json", required=True)
    ap.add_argument("--min-genes", type=int, default=3)
    ap.add_argument("--min-vehicle-cpm", type=float, default=5.0)
    ap.add_argument("--out-scores", required=True)
    ap.add_argument("--out-plot", required=True)
    ap.add_argument("--out-report", required=True)
    ap.add_argument("--out-json", required=True)
    args = ap.parse_args()
    programs = json.loads(args.programs_json)

    a = anndata.read_h5ad(args.h5ad)
    if "pass_qc" in a.obs.columns:
        a = a[a.obs["pass_qc"].astype(bool)].copy()
    cl = str(a.obs["cell_line"].iloc[0])
    obs = a.obs.copy()
    obs["compound"] = obs["compound"].astype(str)
    obs["replicate"] = obs["replicate"].astype(str)
    if args.plate_map:
        pm = pd.read_parquet(args.plate_map).set_index("analysis_index")
        obs = obs.join(pm[["well"]], how="left")
    if "well" not in obs.columns or obs["well"].isna().all():
        obs["well"] = obs["condition"].astype(str) + "_" + obs["replicate"]
    obs["well"] = obs["well"].astype(str)
    obs["is_vehicle"] = obs["is_vehicle"].astype(bool)
    obs["dose_nM"] = obs["dose_nM"].astype(float)

    keys = obs[["compound", "dose_nM", "replicate", "well", "is_vehicle"]]
    code = keys.groupby(list(keys.columns), sort=False, observed=True).ngroup().to_numpy()
    nw = int(code.max()) + 1
    W = sp.csr_matrix((np.ones(len(code)), (code, np.arange(len(code)))), shape=(nw, len(code)))
    WB = (W @ sp.csr_matrix(a.X, dtype=np.float32)).tocsr()
    wells = keys.assign(code=code).drop_duplicates("code").sort_values("code").drop(columns="code").reset_index(drop=True)
    lib = np.asarray(WB.sum(axis=1)).ravel()
    genes = pd.Index(a.var_names.astype(str))
    veh = wells.is_vehicle.to_numpy()

    # programme genes present and expressed in vehicle wells
    used = {}
    for name, spec in programs.items():
        idx = [genes.get_loc(g) for g in spec["genes"] if g in genes]
        if not idx:
            continue
        cpm = WB[:, idx].toarray() / np.maximum(lib, 1)[:, None] * 1e6
        keep = cpm[veh].mean(axis=0) >= args.min_vehicle_cpm
        if keep.sum() >= args.min_genes:
            used[name] = {"genes": [genes[i] for i, k in zip(idx, keep) if k], "cols": np.array(idx)[keep],
                          "sign": -1.0 if spec.get("direction", "up") == "down" else 1.0}
    all_cols = sorted(set(np.concatenate([u["cols"] for u in used.values()]))) if used else []
    L = np.log2(WB[:, all_cols].toarray() / np.maximum(lib, 1)[:, None] * 1e6 + 1) if used else np.zeros((nw, 0))
    pos = {c: i for i, c in enumerate(all_cols)}

    def score(rows, ref_rows):
        mu = L[ref_rows].mean(axis=0)
        sd = np.maximum(L[ref_rows].std(axis=0, ddof=1), 0.1)
        z = (L[rows] - mu) / sd
        return {n: float(z[:, [pos[c] for c in u["cols"]]].mean()) for n, u in used.items()}

    vw = np.flatnonzero(veh)
    vrep = wells.replicate.to_numpy()[vw]
    reps = sorted(set(vrep))
    pairs = list(itertools.product(*[vw[vrep == r] for r in reps[:2]])) if len(reps) >= 2 else [(w,) for w in vw]
    null = pd.DataFrame([score(list(p), np.setdiff1d(vw, p)) for p in pairs])

    rows = []
    for (comp, dose), g in wells[~veh].groupby(["compound", "dose_nM"]):
        sc = score(g.index.to_numpy(), vw)
        rows.append({"compound": comp, "dose_nM": dose, "wells": len(g), **sc})
    scores = pd.DataFrame(rows)
    for n, u in used.items():
        if u["sign"] > 0:
            scores[f"{n}__active"] = scores[n] > null[n].max()
        else:
            scores[f"{n}__active"] = scores[n] < null[n].min()

    wc = pd.read_csv(args.well_counts, sep="\t")
    wc["compound"] = wc["compound"].astype(str)
    vmean = wc.loc[wc.is_vehicle.astype(bool), "norm_cells"].mean()
    via = (wc[~wc.is_vehicle.astype(bool)].groupby(["compound", "dose_nM"]).norm_cells.mean() / vmean).rename("viability")
    emb = pd.read_csv(args.embedding_shift, sep="\t")[["compound", "dose_nM", "cells", "distance_ratio", "beyond_null_max"]]
    emb["compound"] = emb["compound"].astype(str)
    scores = (scores.merge(via.reset_index(), on=["compound", "dose_nM"], how="left")
              .merge(emb.rename(columns={"distance_ratio": "shift", "beyond_null_max": "shift_beyond_null",
                                         "cells": "cells_scored"}), on=["compound", "dose_nM"], how="left"))
    tgt = obs.drop_duplicates("compound").set_index("compound")
    if "target" in tgt.columns:
        scores["target"] = scores.compound.map(tgt["target"].astype(str))
    scores.insert(0, "cell_line", cl)
    scores.to_csv(args.out_scores, sep="\t", index=False)

    progs = list(used)
    act = {n: int(scores[f"{n}__active"].sum()) for n in progs}
    act_comp = {n: int(scores.loc[scores[f"{n}__active"], "compound"].nunique()) for n in progs}
    link = {}
    for n in progs:
        ok = scores[[n, "viability"]].dropna()
        rho, p = stats.spearmanr(ok[n], ok["viability"]) if len(ok) > 5 else (np.nan, np.nan)
        link[n] = {"spearman_with_viability": round(float(rho), 3), "p": float(p)}
    top = {n: scores.sort_values(n, ascending=used[n]["sign"] < 0).head(5)[["compound", "dose_nM", n]].round(2)
           .to_dict(orient="records") for n in progs}
    info = {"cell_line": cl, "wells": int(nw), "vehicle_wells": int(len(vw)), "null_pairs": int(len(null)),
            "programmes": {n: {"genes": used[n]["genes"], "direction": "down" if used[n]["sign"] < 0 else "up",
                               "active_compound_doses": act[n], "active_compounds": act_comp[n], **link[n]}
                           for n in progs},
            "programmes_skipped": [n for n in programs if n not in used], "top": top}
    with open(args.out_json, "w") as fh:
        json.dump(info, fh, indent=1, default=str)

    fig, ax = plt.subplots(1, 2, figsize=(15, 5.5))
    if progs:
        M = scores.groupby("dose_nM")[[f"{n}__active" for n in progs]].mean().T
        M.index = progs
        im = ax[0].imshow(M.to_numpy(), cmap="Reds", vmin=0, aspect="auto")
        ax[0].set_xticks(range(M.shape[1]), [f"{d:g}" for d in M.columns])
        ax[0].set_yticks(range(len(progs)), progs)
        ax[0].set(xlabel="dose (nM)", title=f"{cl}: share of compounds with each programme activated")
        fig.colorbar(im, ax=ax[0])
        r = pd.Series({n: link[n]["spearman_with_viability"] for n in progs}).sort_values()
        ax[1].barh(r.index, r.to_numpy(), color=["#b2182b" if v < 0 else "#2166ac" for v in r])
        ax[1].axvline(0, c="grey")
        ax[1].set(xlabel="Spearman correlation with viability (all compound-doses)",
                  title="Programme score versus viability")
    fig.tight_layout(); fig.savefig(args.out_plot, dpi=120); plt.close(fig)

    R = [f"# Stress programmes: {cl}", "",
         f"{nw} wells ({len(vw)} vehicle). Scores are mean z against vehicle wells; activated means beyond all "
         f"{len(null)} vehicle-well pairs in the expected direction.", "",
         "| programme | direction | genes used | compound-doses activated | compounds activated | Spearman with viability |",
         "|---|---|---|---|---|---|"]
    for n in progs:
        d = info["programmes"][n]
        R.append(f"| {n} | {d['direction']} | {len(d['genes'])} | {d['active_compound_doses']} | {d['active_compounds']} | "
                 f"{d['spearman_with_viability']} |")
    if info["programmes_skipped"]:
        R += ["", f"Skipped (fewer than {args.min_genes} expressed genes): {', '.join(info['programmes_skipped'])}."]
    R += ["", "## Strongest compound-doses per programme", ""]
    for n in progs:
        R.append(f"- **{n}**: " + "; ".join(f"{t['compound']} {t['dose_nM']:g} nM ({t[n]})" for t in top[n]))
    with open(args.out_report, "w") as fh:
        fh.write("\n".join(R) + "\n")
    print("\n".join(R))


if __name__ == "__main__":
    main()
