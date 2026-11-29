# Shared paths, wildcard constraints and target lists.

import os

DATA = config["paths"]["data"]
RES = config["paths"]["results"]
LOGS = config["paths"]["logs"]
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
        if ana.get("plate_source"):
            targets.append(f"{RES}/01_subset/plate_join_report.md")
    return targets
