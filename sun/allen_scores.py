"""Recreate per-cell Allen score differences for the proximity analysis."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from run import acquire, here  # isort: skip

import h5py
import numpy as np
from allen_spage import spage
from check import index, read

from allen import TYPES, column, contrast, load_spatial, smooth_groups


def score_type(name, data, genes, cache, checks):
    take = data["cell_type_annot"] == TYPES[name]
    d = {k: v[take] for k, v in data.items()}
    with np.load(cache / f"300_{name}.npz") as f:
        bank = dict(f)
    common, i, j = np.intersect1d(bank["genes"], genes, return_indices=True)
    if len(common) != 75 or len(bank["genes"]) != 300:
        raise ValueError("Check Allen panel and training references")
    inputs = {**d, "x": d["x"][:, j]}
    results = {}
    for variant in ["shared", "separate"]:
        x, _ = smooth_groups(inputs, variant, name)
        x = np.ascontiguousarray(x, dtype=np.float32)
        score, _ = spage(x, bank, i)
        # Intercepts cancel in each difference and in within-type centering.
        for (ct, comparison, arm), row in checks.items():
            if ct == name and arm == variant:
                value = contrast(score, d["age"], d["lps"], comparison)
                np.testing.assert_allclose(value, float(row["months"]), atol=1e-8, rtol=0)
        results[variant] = score
        if variant == "separate":
            # Additional diagnostic. Remove LPS profiles before fitting the
            # target projection, instead of dropping them only after prediction.
            control = ~d["lps"]
            control_score, _ = spage(x[control], bank, i)
            results["controls_only"] = np.full(len(x), np.nan)
            results["controls_only"][control] = control_score
    print(name, len(results["shared"]), flush=True)
    return take, results


def generate(root, cache, models, workers):
    checks = index(
        [
            r
            for r in read(models, "allen_spatial")
            if r["sheet"] == "main" and r["variant"] in {"shared", "separate"}
        ],
        "cell_type",
        "comparison",
        "variant",
    )
    if len(checks) != 68 or {k[0] for k in checks} != set(TYPES):
        raise ValueError("Missing Allen validation contrasts")
    data, genes = load_spatial(root, [r["gene"] for r in read(models, "coefficients")])
    names = sorted(TYPES, key=lambda n: -int((data["cell_type_annot"] == TYPES[n]).sum()))
    with ThreadPoolExecutor(max_workers=workers) as pool:
        parts = list(pool.map(lambda n: score_type(n, data, genes, cache, checks), names))
    cell = np.full(len(data["x"]), -1, dtype=np.int16)
    scores = {k: np.full(len(cell), np.nan) for k in ("shared", "separate", "controls_only")}
    for name, (take, values) in zip(names, parts, strict=True):
        cell[take] = list(TYPES).index(name)
        for k, vector in scores.items():
            vector[take] = values[k]
    keep = cell >= 0
    regions = []
    for filename in ["allen.h5ad", "allen_lps.h5ad"]:
        with h5py.File(root / filename) as f:
            regions.append(column(f, "obs/tissue"))
    result = {k: data[k][keep] for k in ("donor_id", "slice", "age", "lps", "xy")}
    result.update(
        region=np.concatenate(regions)[keep], cell=cell[keep], types=np.array(list(TYPES))
    )
    for k, a in scores.items():
        valid = keep & ~data["lps"] if k == "controls_only" else keep
        if not np.array_equal(np.isfinite(a), valid):
            raise ValueError("Unexpected missing predictions")
        result[k] = a[keep]
    return {k: v.astype(str) if v.dtype.kind == "O" else v for k, v in result.items()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("cache", type=Path, help="Directory produced by allen_spage.py")
    parser.add_argument("--models", type=Path, default=here / "results")
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--download", action="store_true")
    args = parser.parse_args()
    acquire(args.folder, args.download, "allen_inputs.json")
    data = generate(args.folder, args.cache, args.models, args.workers)
    np.savez(args.cache / "allen_scores.npz", **data)
    print("Verified 68 contrasts on", len(data["cell"]), "cells", flush=True)


if __name__ == "__main__":
    main()
