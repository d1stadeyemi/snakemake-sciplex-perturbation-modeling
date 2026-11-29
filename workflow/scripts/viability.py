#!/usr/bin/env python
"""Viability from hash-based cell counts, following the authors' method.

Python translation of count_cells(), fit_dose_response_models() and
extract_dose_model_stats() in cole-trapnell-lab/sci-plex bin/dose_response.R:

1. Count cells per well (compound, dose, replicate, culture plate, well).
2. Remove plate and replicate effects: Poisson GLM of counts on plate x replicate;
   norm_cells = cells - (fitted - exp(intercept)), floored at 0.
3. For each compound, add every vehicle well at dose 0 and fit a four-parameter
   log-logistic curve (drc LL.4): f(x) = c + (d - c) / (1 + exp(b (log x - log e))).
4. Report EC50 (NA outside the tested doses), upper and lower limits floored at 0,
   fold change (upper - lower) / upper, and viability at each dose = f(dose) / upper.

Uses cells before any QC of ours, as the authors did. Plate and well come from
the plate lookup; without it, plate = replicate and well = sample.
"""
import argparse
import json
import warnings

import anndata
import matplotlib
import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy.optimize import curve_fit

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402


def ll4(x, b, c, d, log_e):
    x = np.asarray(x, dtype=float)
    with np.errstate(divide="ignore", over="ignore", invalid="ignore"):
        z = b * (np.log(x) - log_e)          # x = 0 gives -inf * b
        z = np.where(x == 0, -np.inf * np.sign(b) if b != 0 else 0.0, z)
        return c + (d - c) / (1.0 + np.exp(np.clip(z, -50, 50)))


def fit_ll4(dose, y):
    d0 = float(np.mean(y[dose == 0])) if (dose == 0).any() else float(np.max(y))
    pos = dose[dose > 0]
    p0 = [1.0, float(max(np.min(y), 0)), d0, float(np.log(np.median(pos)))]
    lo = [-20.0, -np.inf, -np.inf, np.log(pos.min()) - 6]
    hi = [20.0, np.inf, np.inf, np.log(pos.max()) + 6]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        popt, _ = curve_fit(ll4, dose, y, p0=p0, bounds=(lo, hi), maxfev=20000)
    return popt


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--h5ad", required=True, help="cell line subset before QC")
    ap.add_argument("--plate-map", default="", help="plate_map.parquet from the plate lookup, or empty")
    ap.add_argument("--plate-summary", default="", help="plate_join_summary.json, to honour its decision")
    ap.add_argument("--toxic-threshold", type=float, default=0.5)
    ap.add_argument("--max-replicate-gap", type=float, default=0.5,
                    help="flag compounds whose per-replicate viability at the top dose differs by more than this")
    ap.add_argument("--min-fold-change", type=float, default=0.25,
                    help="EC50 is reported as reliable only when the fitted drop is at least this large")
    ap.add_argument("--out-wells", required=True)
    ap.add_argument("--out-fits", required=True)
    ap.add_argument("--out-doses", required=True)
    ap.add_argument("--out-plot", required=True)
    ap.add_argument("--out-report", required=True)
    ap.add_argument("--out-json", required=True)
    args = ap.parse_args()

    obs = anndata.read_h5ad(args.h5ad, backed="r").obs.copy()
    cl = str(obs["cell_line"].iloc[0])
    use_plate = False
    if args.plate_map:
        decision = "per_plate"
        if args.plate_summary:
            decision = json.load(open(args.plate_summary)).get("viability_normalisation", "per_plate")
        if decision == "per_plate":
            pm = pd.read_parquet(args.plate_map).set_index("analysis_index")
            obs = obs.join(pm[["plate", "well"]], how="left")
            use_plate = True
    if not use_plate:
        obs["plate"] = obs["replicate"].astype(str)
        if "well" not in obs.columns:
            obs["well"] = obs["condition"].astype(str)
    unmatched = int(obs["plate"].isna().sum())
    obs = obs.dropna(subset=["plate"])

    keys = ["compound", "dose_nM", "replicate", "plate", "well", "is_vehicle"]
    wells = obs.groupby([k for k in keys], observed=True).size().rename("cells").reset_index()
    wells["compound"] = wells["compound"].astype(str)
    wells["plate_rep"] = wells["plate"].astype(str) + "_" + wells["replicate"].astype(str)

    # Plate x replicate normalisation (Poisson GLM, unpenalised as in glmnet lambda = 0)
    if wells["plate_rep"].nunique() > 1:
        X = pd.get_dummies(wells["plate_rep"], drop_first=True, dtype=float)
        X = sm.add_constant(X, has_constant="add")
        glm = sm.GLM(wells["cells"].to_numpy(float), X, family=sm.families.Poisson()).fit()
        fitted = glm.predict(X)
        wells["norm_cells"] = np.maximum(wells["cells"] - (fitted - np.exp(glm.params["const"])), 0)
    else:
        wells["norm_cells"] = wells["cells"].astype(float)
    wells.to_csv(args.out_wells, sep="\t", index=False)

    veh = wells[wells.is_vehicle]
    veh_mean = float(veh.norm_cells.mean())
    fits, dose_rows = [], []
    for comp, g in wells[~wells.is_vehicle].groupby("compound"):
        data = pd.concat([g, veh.assign(compound=comp, dose_nM=0.0)])
        dose, y = data.dose_nM.to_numpy(float), data.norm_cells.to_numpy(float)
        doses = sorted(g.dose_nM.unique())
        rec = {"compound": comp, "n_wells": int(len(g)), "min_dose": float(min(doses)), "max_dose": float(max(doses))}
        try:
            b, c, d, log_e = fit_ll4(dose, y)
            upper, lower = max(d, 0.0), max(c, 0.0)
            ec50 = float(np.exp(log_e))
            rec.update(fit_ok=True, b=b, c_raw=c, d_raw=d, log_e=log_e, lower=lower, upper=upper,
                       ec50=ec50 if rec["min_dose"] <= ec50 <= rec["max_dose"] else np.nan,
                       fold_change=(upper - lower) / upper if upper > 0 else np.nan)
        except Exception as e:  # keep going; report the failure
            b = c = d = log_e = np.nan
            upper = np.nan
            rec.update(fit_ok=False, error=repr(e)[:120])
        for x in doses:
            emp = float(g.loc[g.dose_nM == x, "norm_cells"].mean() / veh_mean) if veh_mean > 0 else np.nan
            model = float(max(ll4(x, b, c, d, log_e), 0.0) / upper) if rec.get("fit_ok") and upper > 0 else np.nan
            dose_rows.append({"compound": comp, "dose_nM": x, "viability_model": model,
                              "viability_empirical": emp,
                              "cells": int(g.loc[g.dose_nM == x, "cells"].sum())})
        top_d = max(doses)
        for rname in sorted(wells.replicate.astype(str).unique()):
            vr = veh[veh.replicate.astype(str) == rname].norm_cells.mean()
            gr = g[(g.dose_nM == top_d) & (g.replicate.astype(str) == rname)].norm_cells
            rec[f"viability_top_{rname}"] = float(gr.mean() / vr) if len(gr) and vr > 0 else np.nan
        fits.append(rec)
    fits = pd.DataFrame(fits)
    if "fold_change" in fits:
        fits["ec50_reliable"] = fits["ec50"].notna() & (fits["fold_change"] >= args.min_fold_change)
    rep_cols = [c for c in fits.columns if c.startswith("viability_top_rep")]
    fits["replicate_gap_top_dose"] = (fits[rep_cols].max(axis=1) - fits[rep_cols].min(axis=1)) if len(rep_cols) >= 2 else np.nan
    fits["replicate_discordant"] = fits["replicate_gap_top_dose"] > args.max_replicate_gap
    doses_df = pd.DataFrame(dose_rows)
    top = doses_df[doses_df.dose_nM == doses_df.dose_nM.max()].set_index("compound")
    fits = fits.merge(top[["viability_model", "viability_empirical"]].add_suffix("_top_dose"),
                      left_on="compound", right_index=True, how="left")
    fits.to_csv(args.out_fits, sep="\t", index=False)
    doses_df.to_csv(args.out_doses, sep="\t", index=False)

    n = len(fits)
    tox_model = int((fits.viability_model_top_dose <= args.toxic_threshold).sum())
    tox_emp = int((fits.viability_empirical_top_dose <= args.toxic_threshold).sum())
    toxic = fits.viability_model_top_dose <= args.toxic_threshold
    tox_consistent = int((toxic & ~fits.replicate_discordant.fillna(False)).sum())
    info = {"cell_line": cl, "normalisation": "per_plate" if use_plate else "per_replicate",
            "cells_without_plate": unmatched, "wells": int(len(wells)), "vehicle_wells": int(len(veh)),
            "compounds": n, "fits_ok": int(fits.fit_ok.sum()),
            "toxic_at_top_dose_model": tox_model, "toxic_at_top_dose_empirical": tox_emp,
            "toxic_at_top_dose_replicate_consistent": tox_consistent,
            "toxic_threshold": args.toxic_threshold}
    with open(args.out_json, "w") as fh:
        json.dump(info, fh, indent=1)

    # Plot: distribution at top dose + curves of the most toxic compounds
    worst = fits.sort_values("viability_model_top_dose").head(11).compound.tolist()
    fig, ax = plt.subplots(3, 4, figsize=(16, 11))
    ax = ax.ravel()
    ax[0].hist(fits.viability_model_top_dose.dropna().clip(0, 1.5), bins=30, color="#4C72B0")
    ax[0].axvline(args.toxic_threshold, color="red", ls="--")
    ax[0].set(title=f"{cl}: viability at top dose", xlabel="model viability (fraction of vehicle)", ylabel="compounds")
    grid = np.logspace(0, np.log10(doses_df.dose_nM.max()) + 0.3, 200)
    for k, comp in enumerate(worst, start=1):
        r = fits.set_index("compound").loc[comp]
        g = wells[(wells.compound == comp)]
        ax[k].scatter(g.dose_nM, g.norm_cells / veh_mean, s=12, label="wells")
        ax[k].scatter(np.full(len(veh), 1.0), veh.norm_cells / veh_mean, s=4, c="grey", alpha=0.3, label="vehicle")
        if r.fit_ok:
            ax[k].plot(grid, ll4(grid, r.b, r.c_raw, r.d_raw, r.log_e) / veh_mean, c="red")
        ax[k].set(xscale="log", ylim=(0, 2), title=comp[:38], xlabel="dose (nM)")
    fig.tight_layout(); fig.savefig(args.out_plot, dpi=110); plt.close(fig)

    L = [f"# Viability: {cl}", "",
         "Method: the authors' count_cells / LL.4 procedure (cole-trapnell-lab/sci-plex, bin/dose_response.R), "
         "using cells before any QC.", "",
         f"- Normalisation: **{info['normalisation'].replace('_', ' ')}** ({info['wells']} wells, "
         f"{info['vehicle_wells']} vehicle wells; {unmatched} cells without a plate dropped).",
         f"- Curves fitted: {info['fits_ok']} of {n} compounds.",
         f"- Viability <= {args.toxic_threshold:g} at the top dose: **{tox_model} of {n} ({tox_model / max(n, 1):.0%})** "
         f"by the fitted curve, {tox_emp} by raw normalised counts.",
         "  The paper reports 52 of 188 compounds (27%) with a decrease of 50% or more at the highest dose.",
         f"- Of those toxic calls, {tox_consistent} have replicates within {args.max_replicate_gap:g} of each other at the top dose; "
         f"the rest rest on one replicate (listed below).", "",
         "## Most toxic at the top dose (fitted curve)", "",
         f"EC50 is shown only when the fitted curve drops by at least {args.min_fold_change:.0%}.", "",
         "| compound | viability at top dose (model) | empirical | per replicate | EC50 (nM) |", "|---|---|---|---|---|"]
    for r in fits.sort_values("viability_model_top_dose").head(25).itertuples():
        ec = (f"{r.ec50:.0f}" if r.ec50_reliable else
              ("no clear drop" if pd.notna(r.ec50) else "outside range")) if r.fit_ok else "fit failed"
        reps_txt = " / ".join(f"{getattr(r, c):.2f}" for c in rep_cols) + (" ⚠" if r.replicate_discordant else "")
        L.append(f"| {r.compound} | {r.viability_model_top_dose:.2f} | {r.viability_empirical_top_dose:.2f} | {reps_txt} | {ec} |")
    disc = fits[toxic & fits.replicate_discordant.fillna(False)]
    L += ["", f"## Toxic calls resting on one replicate ({len(disc)}; ⚠ above)", ""]
    L += [f"- {r.compound}: " + ", ".join(f"{c.replace('viability_top_', '')} {getattr(r, c):.2f}" for c in rep_cols)
          for r in disc.itertuples()] or ["none"]
    for probe in ["Bosutinib", "Dasatinib", "Trametinib", "Triamcinolone"]:
        hit = fits[fits.compound.str.contains(probe, case=False)]
        for r in hit.itertuples():
            L.append(f"\n{r.compound}: viability at top dose {r.viability_model_top_dose:.2f} (model), "
                     f"{r.viability_empirical_top_dose:.2f} (empirical)")
    with open(args.out_report, "w") as fh:
        fh.write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
