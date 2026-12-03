# Shared paths, wildcard constraints and target lists.

import os

DATA = config["paths"]["data"]
RES = config["paths"]["results"]
LOGS = config["paths"]["logs"]
FIGS = config["paths"].get("figures", "figures")
CELL_LINES = list((config.get("analysis") or {}).get("cell_lines", []))
DATASETS = list(config["datasets"])


wildcard_constraints:
    dataset="|".join(DATASETS),


def all_targets():
    """Final outputs of every stage built so far."""
    targets = []
    # Stage 1: data acquisition and metadata inspection
    targets += expand(f"{RES}/00_inspect/{{dataset}}/report.txt", dataset=DATASETS)
    targets.append(f"{RES}/00_inspect/comparison.md")
    # Stage 2a: cell line subset, cell QC, plate lookup
    ana = config.get("analysis")
    if ana:
        targets += expand(f"{RES}/02_qc/{{cell_line}}/qc_report.md", cell_line=ana["cell_lines"])
        for step in ["03_pseudobulk/{cell_line}/pseudobulk_report.md",
                     "04_viability/{cell_line}/viability_report.md",
                     "05_embedding/{cell_line}/umap_report.md",
                     "05_embedding/{cell_line}/marker_report.md",
                     "06_dose_response/{cell_line}/dose_response_report.md"]:
            targets += expand(f"{RES}/{step}", cell_line=ana["cell_lines"])
        targets += expand(f"{FIGS}/{{cell_line}}_dose_response.png", cell_line=ana["cell_lines"])
        if len(ana["cell_lines"]) > 1:
            targets.append(f"{RES}/07_cross_line/cross_line_report.md")
        targets += expand(f"{RES}/08_stress/{{cell_line}}/stress_report.md", cell_line=ana["cell_lines"])
        targets.append(f"{RES}/09_early_warning/early_warning_report.md")
        targets.append(f"{RES}/10_prediction/prediction_report.md")
        if ana.get("plate_source"):
            targets.append(f"{RES}/01_subset/plate_join_report.md")
    return targets
