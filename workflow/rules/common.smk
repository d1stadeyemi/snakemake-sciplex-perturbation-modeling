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
    return targets
