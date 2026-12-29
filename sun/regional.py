"""Evaluate the coronal clocks within and across subregions (Extended Data 5h–j)."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from itertools import pairwise
from pathlib import Path
from tempfile import TemporaryDirectory

from run import acquire, here  # isort: skip

import h5py
import numpy as np
from check import write
from clocks import crossvalidate
from prepare import labels, prepare, propagate, transition
from scipy.stats import pearsonr
from sensitivity import spatial_block


def predict_outside(x, xy, coef):
    """Apply a fixed affine clock after five-neighbour smoothing."""
    if len(x) >= 500:
        graph = transition(xy, 5)
        counts = np.count_nonzero(x, axis=0)
        genes = np.argsort(np.where(counts > 0, counts, len(x) + 1))[:12]
        _, steps = propagate(x[:, genes], graph)
        if steps == 30:
            # At a fixed iteration count, row-normalized smoothing commutes
            # with an affine prediction. Avoid 30 updates of all 300 columns.
            base = x @ coef[:-2] + coef[-1]
            y = base
            for _ in range(30):
                y = 0.8 * (graph @ y) + (1 - 0.8) * base
            return y
    return spatial_block(x, xy, 5) @ coef[:-2] + coef[-1]


def pair_ids(inside, outside):
    """Reproduce the two separately sorted lists indexed by cvi in the source script."""
    if len(inside) > len(outside):
        raise ValueError("Too few outside folds for the published positional pairing")
    pairs = []
    for i, (held, test) in enumerate(zip(sorted(inside), sorted(outside))):
        pairs.append(
            {
                "position": i,
                "held_out_mouse": held,
                "test_mouse": test,
                "same_id": held == test,
                "test_mouse_in_training": test in inside and test != held,
            }
        )
    return pairs


def metrics(y, p):
    if not np.isfinite(p).all():
        raise ValueError("Missing predicted age")
    r = pearsonr(y, p).statistic if np.ptp(y) and np.ptp(p) else None
    return r, np.mean(abs(y - p))


def zero_diagnostic(y, predicted, missing_ages):
    """Illustrate an explicit zero for each unwritten slot, never as a fitted value."""
    return metrics(
        np.concatenate([y, missing_ages]),
        np.concatenate([predicted, np.zeros(len(missing_ages))]),
    )


def regional_type(c, d, scratch, regions, area):
    ct = d["types"][c]
    ids = [m["mouse"] for m in d["mice"]]
    ages = np.array([m["age"] for m in d["mice"]])
    raw = [np.load(scratch / f"{j}_{c}.npy", mmap_mode="r") for j in range(len(ids))]
    idx = [np.flatnonzero(d["ct"][a:b] == c) + a for a, b in pairwise(d["edges"])]
    xy = [d["xy"][ix] for ix in idx]
    region = [area[ix] for ix in idx]
    blocks = [spatial_block(x, points, 20) for x, points in zip(raw, xy)]
    y = np.repeat(ages, [len(x) for x in blocks])
    estimates = np.concatenate(
        [
            blocks[h] @ b[:-2] + b[-1]
            for h, (b, _, _) in crossvalidate(blocks, ages, range(len(ages)))
        ]
    )
    del blocks
    global_r, global_mae = metrics(y, estimates)
    global_rows, regional_rows, folds = [], [], []
    pooled_age, pooled_est = [], []
    unscored = np.zeros(len(y), dtype=bool)
    for p, name in enumerate(regions):
        keys = {"cell_type": ct, "subregion": name}
        sel = np.concatenate(region) == p
        if sel.sum() >= 2:
            r, mae = metrics(y[sel], estimates[sel])
            global_rows.append({**keys, "cells": int(sel.sum()), "r": r, "mae_months": mae})
        if sel.sum() <= 100:
            unscored |= sel
            continue
        masks = [reg == p for reg in region]
        inside = {ids[j]: j for j, mask in enumerate(masks) if mask.any()}
        outside = {ids[j]: j for j, mask in enumerate(masks) if (~mask).any()}
        pairs = pair_ids(inside, outside)
        targets = {pair["held_out_mouse"]: outside[pair["test_mouse"]] for pair in pairs}
        for pair in pairs:
            j = outside[pair["test_mouse"]]
            folds.append({**keys, **pair, "test_cells": int((~masks[j]).sum())})

        # Fit in original H5AD order. The sorted lists affect only mouse pairing.
        ix = list(inside.values())
        blocks = [spatial_block(raw[j][masks[j]], xy[j][masks[j]], 5) for j in ix]
        on_y, on_pred, off_y, off_pred = [], [], [], []
        for h, (b, _, _) in crossvalidate(blocks, ages[ix], range(len(ix))):
            j = ix[h]
            on_y.append(np.full(len(blocks[h]), ages[j]))
            on_pred.append(blocks[h] @ b[:-2] + b[-1])
            k = targets[ids[j]]
            test = ~masks[k]
            off_y.append(np.full(test.sum(), ages[k]))
            off_pred.append(predict_outside(raw[k][test], xy[k][test], b))
        del blocks
        pooled_age.extend(on_y)
        pooled_est.extend(on_pred)
        on_r, on_mae = metrics(np.concatenate(on_y), np.concatenate(on_pred))
        off_r, off_mae = metrics(np.concatenate(off_y), np.concatenate(off_pred))
        regional_rows.append(
            {
                **keys,
                "folds": len(pairs),
                "on_cells": int(sel.sum()),
                "off_cells": sum(map(len, off_y)),
                "omitted_outside_mice": len(outside) - len(pairs),
                "overlap_folds": sum(r["test_mouse_in_training"] for r in pairs),
                "on_r": on_r,
                "on_mae": on_mae,
                "off_r": off_r,
                "off_mae": off_mae,
            }
        )
    actual, fitted = np.concatenate(pooled_age), np.concatenate(pooled_est)
    if len(actual) + unscored.sum() != len(y):
        raise ValueError("Incomplete accounting of regional predictions")
    on_r, on_mae = metrics(actual, fitted)
    zero_r, zero_mae = zero_diagnostic(actual, fitted, y[unscored])
    summary = {
        "cell_type": ct,
        "global_r": global_r,
        "global_mae": global_mae,
        "subregions": len(regional_rows),
        "on_cells": sum(map(len, pooled_age)),
        "on_r": on_r,
        "on_mae": on_mae,
        "off_r": np.mean([r["off_r"] for r in regional_rows if r["off_r"] is not None]),
        "off_mae": np.mean([r["off_mae"] for r in regional_rows]),
        "folds": len(folds),
        "overlap_folds": sum(r["test_mouse_in_training"] for r in folds),
        "unscored_cells": int(unscored.sum()),
        "zero_diagnostic_r": zero_r,
        "zero_diagnostic_mae": zero_mae,
    }
    print(ct, len(regional_rows), len(folds), summary["overlap_folds"], flush=True)
    return global_rows, regional_rows, folds, summary


def calculate(root, out, workers):
    path = root / "aging_coronal.h5ad"
    with h5py.File(path) as f:
        names, area = labels(f, "subregion")
    with TemporaryDirectory(dir=root, prefix="coronal-") as tmp:
        scratch = Path(tmp)
        d = prepare(path, scratch)
        order = np.argsort(-np.bincount(d["ct"]))
        with ThreadPoolExecutor(max_workers=workers) as pool:
            results = dict(
                zip(order, pool.map(lambda c: regional_type(c, d, scratch, names, area), order))
            )
        ordered = [results[i] for i in range(len(results))]
    for j, key in enumerate(["global_regions", "regional_clocks", "regional_folds"]):
        write(out / (key + ".csv"), [row for result in ordered for row in result[j]])
    write(out / "regional_summary.csv", [result[3] for result in ordered])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--workers", type=int, choices=range(1, 5), default=2)
    parser.add_argument("--output", type=Path, default=here / "results")
    parser.add_argument("--download", action="store_true")
    args = parser.parse_args()
    args.output.mkdir(exist_ok=True, parents=True)
    acquire(args.folder, args.download)
    calculate(args.folder, args.output, args.workers)


if __name__ == "__main__":
    main()
