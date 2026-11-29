#!/usr/bin/env python
"""Look up plate and well for analysis cells from a second dataset, by barcode.

sciplex3_raw has no plate or well, but scPerturb's version of the same screen
does. sciplex3_raw barcodes carry a batch suffix (e.g. '-0-0') that scPerturb
barcodes lack, so the suffix is stripped before matching. A match is kept only
if the stripped barcode is unique on both sides and cell line, compound, dose
and replicate all agree.

Outputs a mapping table (analysis barcode -> plate, well) and a report with the
match rate, which later stages use to decide whether viability can be
normalised per plate.
"""
import argparse
import json
import re

import pandas as pd

SUFFIX = re.compile(r"(-\d+)+$")


def norm_compound(s, vehicle_labels):
    s = s.astype(object).map(lambda v: "" if pd.isna(v) else str(v)).str.strip().str.replace(r"\s+", " ", regex=True)
    return s.where(~s.isin(vehicle_labels), "Vehicle")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--analysis-obs", required=True, help="obs.parquet of the analysis dataset")
    ap.add_argument("--plate-obs", required=True, help="obs.parquet of the dataset with plate/well")
    ap.add_argument("--a-cols", nargs=4, metavar=("CELL_LINE", "COMPOUND", "DOSE", "REPLICATE"), required=True)
    ap.add_argument("--p-cols", nargs=6, metavar=("CELL_LINE", "COMPOUND", "DOSE", "REPLICATE", "PLATE", "WELL"),
                    required=True)
    ap.add_argument("--p-time-col", default="time")
    ap.add_argument("--p-time", type=float, default=24.0)
    ap.add_argument("--vehicle-labels", nargs="+", default=["Vehicle", "control"])
    ap.add_argument("--min-match-rate", type=float, default=0.9)
    ap.add_argument("--out-map", required=True)
    ap.add_argument("--out-report", required=True)
    ap.add_argument("--out-json", required=True)
    args = ap.parse_args()

    a = pd.read_parquet(args.analysis_obs)
    p = pd.read_parquet(args.plate_obs)
    acl, acp, ado, are = args.a_cols
    pcl, pcp, pdo, pre, ppl, pwe = args.p_cols
    if args.p_time_col in p.columns:
        p = p[p[args.p_time_col] == args.p_time]

    a_idx = pd.Series(a.index.astype(str), index=a.index)
    suffix = a_idx.str.extract(r"((?:-\d+)+)$")[0].fillna("")
    a["barcode"] = a_idx.str.replace(SUFFIX, "", regex=True).to_numpy()
    p["barcode"] = pd.Series(p.index.astype(str), index=p.index).str.replace(SUFFIX, "", regex=True).to_numpy()

    a_dup = a["barcode"].duplicated(keep=False)
    p_dup = p["barcode"].duplicated(keep=False)
    au, pu = a[~a_dup], p[~p_dup]

    j = au.reset_index(names="analysis_index").merge(
        pu[["barcode", pcl, pcp, pdo, pre, ppl, pwe]].rename(columns=lambda c: c if c == "barcode" else f"p_{c}"),
        on="barcode", how="inner")
    agree = pd.DataFrame({
        "cell_line": j[acl].astype(str).to_numpy() == j[f"p_{pcl}"].astype(str).to_numpy(),
        "compound": norm_compound(j[acp], args.vehicle_labels).to_numpy()
                    == norm_compound(j[f"p_{pcp}"], args.vehicle_labels).to_numpy(),
        "dose": pd.to_numeric(j[ado], errors="coerce").fillna(0).to_numpy()
                == pd.to_numeric(j[f"p_{pdo}"], errors="coerce").fillna(0).to_numpy(),
        "replicate": j[are].astype(str).to_numpy() == j[f"p_{pre}"].astype(str).to_numpy(),
    })
    j["all_agree"] = agree.all(axis=1).to_numpy()
    good = j[j.all_agree]
    mapping = good[["analysis_index", "barcode", f"p_{ppl}", f"p_{pwe}"]].rename(
        columns={f"p_{ppl}": "plate", f"p_{pwe}": "well"})
    mapping = mapping.astype(str)
    mapping.to_parquet(args.out_map, index=False)

    n = len(a)
    per_line = (a.assign(matched=a.index.astype(str).isin(set(mapping.analysis_index)))
                .groupby(acl, observed=True)["matched"].mean().round(4).to_dict())
    rate = len(mapping) / n
    decision = "per_plate" if rate >= args.min_match_rate else "per_replicate"
    info = {
        "analysis_cells": n, "plate_cells_at_time": int(len(p)),
        "analysis_suffixes": suffix.value_counts().to_dict(),
        "analysis_barcodes_duplicated_after_strip": int(a_dup.sum()),
        "plate_barcodes_duplicated": int(p_dup.sum()),
        "barcode_matches": int(len(j)),
        "agreement_rates": {k: round(float(v), 4) for k, v in agree.mean().items()} if len(j) else {},
        "matched_and_consistent": int(len(mapping)),
        "match_rate": round(rate, 4), "match_rate_by_cell_line": per_line,
        "min_match_rate": args.min_match_rate, "viability_normalisation": decision,
    }
    with open(args.out_json, "w") as fh:
        json.dump(info, fh, indent=1, default=str)
    L = ["# Plate and well lookup by barcode", "",
         f"Analysis cells: {n}. Plate-source cells at {args.p_time:g} h: {len(p)}.",
         f"Batch suffixes on analysis barcodes: {info['analysis_suffixes']}",
         f"Analysis barcodes no longer unique after stripping the suffix: {a_dup.sum()} (excluded)",
         f"Duplicated plate-source barcodes: {p_dup.sum()} (excluded)",
         f"Barcode matches: {len(j)}. Label agreement among matches: {info['agreement_rates']}",
         f"Matched with all labels consistent: {len(mapping)} ({rate:.1%} of analysis cells)",
         f"By cell line: {per_line}", "",
         f"Decision: viability normalised **{decision.replace('_', ' ')}** "
         f"(threshold {args.min_match_rate:.0%} of cells matched)."]
    with open(args.out_report, "w") as fh:
        fh.write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
