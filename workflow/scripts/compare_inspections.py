#!/usr/bin/env python
"""Put the inspection summaries of several .h5ad files side by side.

Usage:
  python compare_inspections.py --summaries a/summary.json b/summary.json --names a b --out comparison.md
"""
import argparse
import json


def fmt(v):
    if isinstance(v, list):
        return ", ".join(map(str, v)) if v else "none"
    return "n/a" if v is None else str(v)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--summaries", nargs="+", required=True)
    ap.add_argument("--names", nargs="+", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    assert len(args.summaries) == len(args.names), "one name per summary"

    S = {n: json.load(open(p)) for n, p in zip(args.names, args.summaries)}
    names = list(S)

    def row(label, getter):
        cells = []
        for n in names:
            try:
                cells.append(fmt(getter(S[n])))
            except (KeyError, IndexError, TypeError):
                cells.append("n/a")
        return f"| {label} | " + " | ".join(cells) + " |"

    lines = ["# Dataset comparison", "",
             "| | " + " | ".join(names) + " |",
             "|---|" + "---|" * len(names)]
    lines += [
        row("file size (GB)", lambda s: s["size_gb"]),
        row("cells", lambda s: s["n_obs"]),
        row("genes", lambda s: s["n_vars"]),
        row("gene IDs Ensembl (fraction)", lambda s: round(s["var_index_ensembl_fraction"], 2)),
        row("layers", lambda s: s["layers"]),
        row("has .raw", lambda s: s["has_raw"]),
        row("X verdict", lambda s: s["matrices"]["X"]["verdict"]),
        row("X dtype", lambda s: s["matrices"]["X"]["dtype"]),
        row("X median counts per cell", lambda s: s["matrices"]["X"]["row_sum_median"]),
        row("raw/X verdict", lambda s: s["matrices"]["raw/X"]["verdict"]),
        row("number of obs columns", lambda s: len(s["obs_columns"])),
    ]
    roles = sorted({r for s in S.values() for r in s["guessed_roles"]})
    lines += [row(f"guessed {r} column", lambda s, r=r: s["guessed_roles"][r]) for r in roles]
    lines += [row("SMILES-like keys in uns", lambda s: s["uns_smiles_hits"])]

    lines += ["", "## Layer verdicts", ""]
    for n in names:
        for k, m in S[n]["matrices"].items():
            lines.append(f"- {n} `{k}`: {m.get('verdict', m.get('error'))}")

    lines += ["", "## obs columns", ""]
    for n in names:
        lines.append(f"- **{n}**: {', '.join(S[n]['obs_columns'])}")

    with open(args.out, "w") as fh:
        fh.write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
