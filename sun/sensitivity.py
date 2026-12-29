"""Refit the 14 coronal clocks in Extended Data Figure 5a at eight neighbourhood sizes."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from itertools import pairwise
from pathlib import Path
from tempfile import TemporaryDirectory

from run import acquire, here  # isort: skip

import numpy as np
from check import table, write
from clocks import crossvalidate
from prepare import prepare, propagate, smooth, transition
from scipy.stats import pearsonr

SIZES = tuple(range(5, 41, 5))


def spatial_block(x, xy, k):
    """Use a subset only to certify that all 30 iterations are necessary."""
    if len(x) < 500:
        return smooth(x, xy, k)[0]
    graph = transition(xy, k)
    counts = np.count_nonzero(x, axis=0)
    genes = np.argsort(np.where(counts > 0, counts, len(x) + 1))[:12]
    _, iterations = propagate(x[:, genes], graph)
    if iterations < 30:
        return propagate(x, graph)[0]
    # At every earlier step at least one of these genes failed the stopping rule.
    # Run the full matrix for 30 updates without repeating the convergence checks.
    y = x
    initial = (1 - 0.8) * x
    for _ in range(30):
        z = graph @ y
        z *= 0.8
        z += initial
        y = z
    return y


def assess(blocks, ages):
    """Fit on 19 mice and score the remaining mouse, once per mouse."""
    preds = []
    for j, (coef, _, _) in crossvalidate(blocks, ages, range(len(ages))):
        preds.append(blocks[j] @ coef[:-2] + coef[-1])
    y = np.repeat(ages, [len(x) for x in blocks])
    estimates = np.concatenate(preds)
    if not np.isfinite(estimates).all() or len(estimates) != len(y):
        raise ValueError("Incomplete held-out predictions")
    return pearsonr(y, estimates).statistic, np.mean(abs(y - estimates))


def fit(cell_type, k, d, scratch):
    c = list(d["types"]).index(cell_type)
    ages = np.array([m["age"] for m in d["mice"]])
    blocks = []
    for j, (a, b) in enumerate(pairwise(d["edges"])):
        x = np.load(scratch / f"{j}_{c}.npy", mmap_mode="r")
        xy = d["xy"][a:b][d["ct"][a:b] == c]
        blocks.append(spatial_block(x, xy, k))
    r, mae = assess(blocks, ages)
    n = sum(map(len, blocks))
    print(cell_type, k, n, round(r, 5), round(mae, 5), flush=True)
    return {
        "cell_type": cell_type,
        "neighbours": k,
        "mice": len(ages),
        "cells": n,
        "r": r,
        "mae_months": mae,
    }


def sweep(root, out, workers):
    targets = table(root, 10)[0][1:]
    with TemporaryDirectory(dir=root, prefix="coronal-") as tmp:
        scratch = Path(tmp)
        d = prepare(root / "aging_coronal.h5ad", scratch)
        print("Normalized", len(d["ct"]), "cells", flush=True)
        counts = dict(zip(d["types"], np.bincount(d["ct"])))
        jobs = [(name, k) for name in targets for k in SIZES]
        jobs.sort(key=lambda t: (t[0] not in ("Neuroblast", "NSC"), -counts[t[0]] * t[1]))
        with ThreadPoolExecutor(max_workers=workers) as pool:
            rows = list(pool.map(lambda job: fit(*job, d, scratch), jobs))
    rows.sort(key=lambda r: (r["neighbours"], targets.index(r["cell_type"])))
    write(out / "sensitivity.csv", rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--download", action="store_true")
    parser.add_argument("--output", type=Path, default=here / "results")
    parser.add_argument("--workers", type=int, choices=range(1, 7), default=2)
    args = parser.parse_args()
    args.output.mkdir(exist_ok=True, parents=True)
    acquire(args.folder, args.download)
    sweep(args.folder, args.output, args.workers)


if __name__ == "__main__":
    main()
