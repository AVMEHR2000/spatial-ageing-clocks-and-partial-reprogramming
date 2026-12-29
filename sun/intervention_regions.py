"""Recalculate the heat maps for older mice in Figure 3f and 3g of Sun et al."""

import argparse
from pathlib import Path

from run import acquire, here  # isort: skip

import h5py
import numpy as np
from check import read, table, write
from prepare import labels
from transfer import COHORTS, predict

REGIONS = ["CTX", "STR", "CC/ACO", "VEN"]


def contrast(treated, control):
    """Notebook 4A requires at least 50 cells in the older intervention group."""
    a, b = (np.concatenate(list(arm.values())) for arm in (treated, control))
    return {
        "treated_mice": sum(len(x) > 0 for x in treated.values()),
        "control_mice": sum(len(x) > 0 for x in control.values()),
        "treated_cells": len(a),
        "control_cells": len(b),
        "months": np.median(a) - np.median(b) if len(a) >= 50 and len(b) else None,
    }


def calculate(root, models, out):
    reference = table(root, 10)[0][1:]
    params = read(models, "transfer_parameters")
    training_ids = {r["mouse"] for r in read(models, "mice")}
    rows = []
    for panel, figure, treated, control in [
        ("3d", "3f", "old_exercise", "old_control"),
        ("3e", "3g", "old_treatment", "old_notreatment"),
    ]:
        key = COHORTS[panel][0]
        path = root / (key + ".h5ad")
        with h5py.File(path) as f:
            present, _ = labels(f, "celltype")
        targets = [ct for ct in reference if ct in present]
        regional = {}
        predict(path, panel, targets, params, training_ids, regional)
        for ct in targets:
            for region in REGIONS:
                result = contrast(regional[treated, ct, region], regional[control, ct, region])
                rows.append(
                    {"panel": figure, "dataset": key, "cell_type": ct, "region": region, **result}
                )
    write(out / "intervention_regions.csv", rows)
    print("Regional estimates", sum(r["months"] is not None for r in rows), "of", len(rows))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--models", type=Path, default=here / "results")
    parser.add_argument("--output", type=Path, default=here / "results")
    parser.add_argument("--download", action="store_true")
    args = parser.parse_args()
    args.output.mkdir(exist_ok=True, parents=True)
    acquire(args.folder, args.download, "cohort_inputs.json")
    calculate(args.folder, args.models, args.output)


if __name__ == "__main__":
    main()
