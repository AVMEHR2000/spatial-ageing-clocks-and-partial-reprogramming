"""Cross-check every neural clock and fold in the neighbourhood sweep with LassoCV."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from itertools import pairwise
from pathlib import Path
from tempfile import TemporaryDirectory

from run import acquire, here  # isort: skip

import numpy as np
from check import read, write
from clocks import crossvalidate
from prepare import prepare, smooth
from scipy.stats import pearsonr
from sklearn.linear_model import LassoCV
from sklearn.preprocessing import StandardScaler


def check(row, d, scratch):
    ct = row["cell_type"]
    k = int(row["neighbours"])
    c = list(d["types"]).index(ct)
    blocks = []
    for j, (a, b) in enumerate(pairwise(d["edges"])):
        x = np.load(scratch / f"{j}_{c}.npy")
        xy = d["xy"][a:b][d["ct"][a:b] == c]
        blocks.append(smooth(x, xy, k)[0])
    ages = np.array([m["age"] for m in d["mice"]])
    actual = np.repeat(ages, [len(x) for x in blocks])
    ids = np.repeat(np.arange(len(ages)), [len(x) for x in blocks])
    x = np.vstack(blocks)
    direct = np.full(len(x), np.nan)
    discrepancies = []
    for j, (coef, _, _) in crossvalidate(blocks, ages, range(len(ages))):
        test = ids == j
        scaler = StandardScaler().fit(x[~test])
        model = LassoCV(alphas=20, cv=5, max_iter=10000)
        model.fit(scaler.transform(x[~test]), actual[~test])
        direct[test] = model.predict(scaler.transform(x[test]))
        accelerated = blocks[j] @ coef[:-2] + coef[-1]
        discrepancies.append(np.max(np.abs(accelerated - direct[test])))
    r = pearsonr(actual, direct).statistic
    mae = np.mean(abs(actual - direct))
    np.testing.assert_allclose(
        [r, mae], [float(row["r"]), float(row["mae_months"])], atol=1e-8, rtol=0
    )
    if max(discrepancies) > 1e-8:
        raise ValueError(f"Prediction discrepancy for {ct}, k={k}")
    print(ct, k, len(discrepancies), max(discrepancies), flush=True)
    return {
        "cell_type": ct,
        "neighbours": k,
        "held_out_mice": len(discrepancies),
        "cells": len(actual),
        "direct_r": r,
        "direct_mae_months": mae,
        "max_prediction_error_vs_direct_months": max(discrepancies),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--output", type=Path, default=here / "results")
    args = parser.parse_args()
    acquire(args.folder, False)
    rows = [r for r in read(args.output, "sensitivity") if r["cell_type"] in ("NSC", "Neuroblast")]
    if len(rows) != 16:
        raise ValueError("Expected two cell types and eight neighbourhood sizes")
    with TemporaryDirectory(dir=args.folder, prefix="coronal-") as tmp:
        scratch = Path(tmp)
        d = prepare(args.folder / "aging_coronal.h5ad", scratch)
        with ThreadPoolExecutor(2) as pool:
            result = list(pool.map(lambda row: check(row, d, scratch), rows))
    write(args.output / "neural_validation.csv", result)


if __name__ == "__main__":
    main()
