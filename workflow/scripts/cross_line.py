#!/usr/bin/env python
"""Results combined across cell lines, in the form the paper reports them.

- Toxic compounds as the authors define them (Notebook4_Figure3.R): fitted viability
  below 0.5 at any dose, in at least one cell line (union). Paper: 52 of 188.
  Counted under each plate correction.
- Cell-line-specific toxicity: compounds toxic in exactly one line (paper example:
  bosutinib in K562).
- Dose-dependent genes in at least one line: union of each line's significant genes.
  Paper: 6,238 (cell-level test, Holm per line).
"""
import argparse
import json

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cell-lines", nargs="+", required=True)
    ap.add_argument("--comparisons", nargs="+", required=True, help="correction_comparison.tsv per line, same order")
    ap.add_argument("--viability-summaries", nargs="+", required=True)
    ap.add_argument("--cell-tests", nargs="+", required=True, help="cell_level_tests.parquet per line")
    ap.add_argument("--well-tests", nargs="+", required=True, help="well_level_tests.parquet per line")
    ap.add_argument("--threshold", type=float, default=0.5)
    ap.add_argument("--alpha", type=float, default=0.05)
    ap.add_argument("--out-table", required=True)
    ap.add_argument("--out-plot", required=True)
    ap.add_argument("--out-report", required=True)
    ap.add_argument("--out-json", required=True)
    args = ap.parse_args()
    lines = args.cell_lines

    comps, chosen = {}, {}
    for cl, f, js in zip(lines, args.comparisons, args.viability_summaries):
        comps[cl] = pd.read_csv(f, sep="\t", index_col=0)
        chosen[cl] = json.load(open(js)).get("plate_correction", "ratio_median")
    methods = [c.replace("viability_min_", "") for c in comps[lines[0]].columns if c.startswith("viability_min_")]
    all_comp = sorted(set().union(*[set(c.index) for c in comps.values()]))

    # toxic at any dose, per line and method
    tox = {}
    for m in methods + ["chosen"]:
        for cl in lines:
            col = f"viability_min_{chosen[cl] if m == 'chosen' else m}"
            tox[(m, cl)] = comps[cl][col].reindex(all_comp) < args.threshold
    counts = pd.DataFrame({m: {cl: int(tox[(m, cl)].sum()) for cl in lines} for m in methods + ["chosen"]}).T
    counts["union"] = [int(pd.concat([tox[(m, cl)] for cl in lines], axis=1).any(axis=1).sum()) for m in counts.index]
    hc = {cl: set(comps[cl].index[comps[cl]["toxic_all_corrections"].astype(bool)]) for cl in lines
          if "toxic_all_corrections" in comps[cl].columns}

    table = pd.DataFrame(index=all_comp)
    for cl in lines:
        table[f"min_viability_{cl}"] = comps[cl][f"viability_min_{chosen[cl]}"].reindex(all_comp).round(3)
        table[f"min_viability_authors_{cl}"] = comps[cl].get("viability_min_authors", pd.Series(dtype=float)).reindex(all_comp).round(3)
        table[f"toxic_{cl}"] = tox[("chosen", cl)].to_numpy()
    tcols = [f"toxic_{cl}" for cl in lines]
    table["n_lines_toxic"] = table[tcols].sum(axis=1)
    table["toxic_in_only"] = [next((cl for cl in lines if r[f"toxic_{cl}"]), "") if r.n_lines_toxic == 1 else ""
                              for _, r in table.iterrows()]
    table.index.name = "compound"
    table.to_csv(args.out_table, sep="\t")
    specific = table[table.n_lines_toxic == 1]

    # dose-dependent genes, union over lines
    genes = {}
    for cl, fc, fw in zip(lines, args.cell_tests, args.well_tests):
        c = pd.read_parquet(fc, columns=["gene", "q_holm", "q_bh"])
        w = pd.read_parquet(fw, columns=["gene", "q_holm", "q_bh"])
        genes[cl] = {"cell_holm": set(c.gene[c.q_holm < args.alpha]), "cell_bh": set(c.gene[c.q_bh < args.alpha]),
                     "well_holm": set(w.gene[w.q_holm < args.alpha]), "well_bh": set(w.gene[w.q_bh < args.alpha])}
    gtab = pd.DataFrame({k: {**{cl: len(genes[cl][k]) for cl in lines},
                             "union": len(set().union(*[genes[cl][k] for cl in lines])),
                             "all lines": len(set.intersection(*[genes[cl][k] for cl in lines]))}
                         for k in ["cell_holm", "cell_bh", "well_holm", "well_bh"]}).T

    info = {"cell_lines": lines, "compounds": len(all_comp), "plate_correction_used": chosen,
            "toxic_any_dose_counts": counts.to_dict(orient="index"),
            "toxic_all_corrections_per_line": {cl: sorted(v) for cl, v in hc.items()},
            "toxic_in_one_line_only": {cl: sorted(specific.index[specific.toxic_in_only == cl]) for cl in lines},
            "dose_dependent_genes": gtab.to_dict(orient="index")}
    with open(args.out_json, "w") as fh:
        json.dump(info, fh, indent=1, default=str)

    fig, ax = plt.subplots(1, 2, figsize=(14, 5))
    x = np.arange(len(lines) + 1)
    wdt = 0.8 / len(methods)
    for k, m in enumerate(methods):
        ax[0].bar(x + k * wdt, counts.loc[m, lines + ["union"]], wdt, label=m)
    ax[0].axhline(52, c="red", ls="--", label="paper: 52 (union)")
    ax[0].set_xticks(x + wdt * (len(methods) - 1) / 2, lines + ["union"])
    ax[0].set(ylabel=f"compounds with viability < {args.threshold:g} at any dose",
              title="Toxic compounds by plate correction (authors' definition)")
    ax[0].legend(fontsize=8)
    for k, key in enumerate(["cell_holm", "well_holm"]):
        ax[1].bar(x + k * 0.4, gtab.loc[key, lines + ["union"]], 0.4,
                  label={"cell_holm": "cells as samples (authors' test)", "well_holm": "wells as samples"}[key])
    ax[1].axhline(6238, c="red", ls="--", label="paper: 6,238 (union)")
    ax[1].set_xticks(x + 0.2, lines + ["union"])
    ax[1].set(ylabel="dose-dependent genes (Holm)", title="Genes dose-dependent for at least one compound")
    ax[1].legend(fontsize=8)
    fig.tight_layout(); fig.savefig(args.out_plot, dpi=120); plt.close(fig)

    L = [f"# Across cell lines: {', '.join(lines)}", "",
         "## Toxic compounds (authors' definition: fitted viability < 0.5 at any dose)", "",
         f"Paper: 52 of 188, the union over A549, K562 and MCF7. Correction used per line: "
         + ", ".join(f"{cl} {chosen[cl]}" for cl in lines) + " ('chosen' row).", "",
         counts.to_markdown(), ""]
    if hc:
        L += ["Toxic at the top dose under all three corrections (high confidence): "
              + "; ".join(f"{cl} {len(v)}" for cl, v in hc.items())
              + f"; union {len(set().union(*hc.values()))}.", ""]
    L += ["## Toxic in one cell line only (chosen correction)", ""]
    for cl in lines:
        names = info["toxic_in_one_line_only"][cl]
        L.append(f"- **{cl}** ({len(names)}): " + (", ".join(names) if names else "none"))
    probe = table[table.index.str.contains("Bosutinib", case=False)]
    for comp, r in probe.iterrows():
        L.append("")
        L.append(f"{comp} (paper: toxic in K562 only): minimum viability "
                 + ", ".join(f"{cl} {r[f'min_viability_{cl}']:.2f}" for cl in lines))
    L += ["", "## Dose-dependent genes (significant for at least one compound)", "",
          "Paper: 6,238 genes in at least one line, from the cell-level test.", "", gtab.to_markdown(), ""]
    with open(args.out_report, "w") as fh:
        fh.write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
