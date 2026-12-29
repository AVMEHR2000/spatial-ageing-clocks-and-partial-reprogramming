"""Run the coronal cohort analysis from the published H5AD and supplementary tables."""

import argparse
import hashlib
import json
import os
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from tempfile import TemporaryDirectory

for name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[name] = "1"

import numpy as np
from check import check, write
from clocks import crossvalidate
from prepare import prepare, smooth
from scipy.stats import pearsonr

here = Path(__file__).resolve().parent


def acquire(root, fetch, manifest="inputs.json"):
    root.mkdir(exist_ok=True, parents=True)
    for name, item in json.loads((here / manifest).read_text()).items():
        f = root / name
        if not f.exists() and fetch:
            tmp = f.with_suffix(f.suffix + ".part")
            subprocess.run(
                ["curl", "-fL", "--retry", "3", "-C", "-", item["url"], "-o", str(tmp)], check=True
            )
            with tmp.open("rb") as h:
                if hashlib.file_digest(h, "sha256").hexdigest() != item["sha256"]:
                    raise ValueError(name)
            tmp.rename(f)
        with f.open("rb") as h:
            if (
                f.stat().st_size != item["bytes"]
                or hashlib.file_digest(h, "sha256").hexdigest() != item["sha256"]
            ):
                raise ValueError(
                    f"Different release for {name}. Keep the original file and check provenance."
                )
        print("Verified", name, flush=True)


def fit_type(c, d, scratch):
    cell_type = d["types"][c]
    ages = np.array([m["age"] for m in d["mice"]])
    blocks = [np.load(scratch / f"{j}_{c}.npy", mmap_mode="r") for j in range(len(ages))]
    observed = np.repeat(ages, [len(x) for x in blocks])
    summaries = []
    mouse_results = []
    for method in ["SingleCell", "SpatialSmooth"]:
        if method == "SpatialSmooth":
            for j, (a, b) in enumerate(zip(d["edges"], d["edges"][1:])):
                xy = d["xy"][a:b][d["ct"][a:b] == c]
                blocks[j], _ = smooth(blocks[j], xy)
        preds = {}
        for held, (coef, alpha, scaled) in crossvalidate(blocks, ages):
            if held is None:
                # Use all 20 mice only for the published weights and out-of-cohort predictions.
                if method == "SpatialSmooth":
                    full = scaled
                    parameters = np.r_[coef[:-2], coef[-1]]
            else:
                preds[held] = blocks[held] @ coef[:-2] + coef[-1]
        estimates = np.concatenate([preds[j] for j in range(len(ages))])
        if not np.isfinite(estimates).all() or len(estimates) != len(observed):
            raise ValueError("Incomplete held-out predictions")
        if method == "SpatialSmooth":
            spatial_predictions = estimates
        medians = [np.median(preds[j]) for j in range(len(ages))]
        for j, m in enumerate(d["mice"]):
            mouse_results.append(
                {
                    "cell_type": cell_type,
                    "method": method,
                    "mouse": m["mouse"],
                    "age": m["age"],
                    "cells": len(preds[j]),
                    "median_prediction": medians[j],
                }
            )
        r = pearsonr(observed, estimates)
        mr = pearsonr(ages, medians)
        lo, hi = r.confidence_interval()
        mlo, mhi = mr.confidence_interval()
        summaries.append(
            {
                "cell_type": cell_type,
                "method": method,
                "cells": len(observed),
                "r": r.statistic,
                "low": lo,
                "high": hi,
                "mouse_r": mr.statistic,
                "mouse_low": mlo,
                "mouse_high": mhi,
                "mae": np.mean(abs(observed - estimates)),
            }
        )
    print(cell_type, len(observed), flush=True)
    return summaries, mouse_results, full, parameters, spatial_predictions


def composition(d):
    rows = []
    for m, a, b in zip(d["mice"], d["edges"], d["edges"][1:]):
        for region in ["all regions", *d["regions"]]:
            ct = d["ct"][a:b]
            if region != "all regions":
                ct = ct[d["region"][a:b] == list(d["regions"]).index(region)]
            for name, count in zip(d["types"], np.bincount(ct, minlength=len(d["types"]))):
                rows.append(
                    {
                        "mouse": m["mouse"],
                        "region": region,
                        "cell_type": name,
                        "cells": count,
                        "total": len(ct),
                        "fraction": count / len(ct),
                    }
                )
    return rows


def train(root, out, workers, proximity=False):
    with TemporaryDirectory(dir=root, prefix="coronal-") as folder:
        scratch = Path(folder)
        d = prepare(root / "aging_coronal.h5ad", scratch)
        write(out / "mice.csv", d["mice"])
        write(out / "fractions.csv", composition(d))
        print("Normalized", len(d["ct"]), "cells", flush=True)
        order = np.argsort(np.bincount(d["ct"]))
        with ThreadPoolExecutor(max_workers=workers) as pool:
            fits = dict(zip(order, pool.map(lambda c: fit_type(c, d, scratch), order)))
        if proximity:
            # Restore the original H5AD order across all cell types.
            predicted = np.full(len(d["ct"]), np.nan)
            for c, result in fits.items():
                predicted[d["ct"] == c] = result[4]
            if not np.isfinite(predicted).all():
                raise ValueError("Missing out-of-fold predictions")
        write(out / "clocks.csv", [row for c in range(len(fits)) for row in fits[c][0]])
        write(out / "mouse_predictions.csv", [row for c in range(len(fits)) for row in fits[c][1]])
        write(
            out / "coefficients.csv",
            [
                dict(gene=g, **{name: fits[c][2][i] for c, name in enumerate(d["types"])})
                for i, g in enumerate(d["genes"])
            ],
        )
        write(
            out / "transfer_parameters.csv",
            [
                dict(term=g, **{name: fits[c][3][i] for c, name in enumerate(d["types"])})
                for i, g in enumerate([*d["genes"], "(intercept)"])
            ],
        )
    if proximity:
        from proximity import reproduce

        reproduce(root, out, predicted, workers)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "folder", type=Path, help="Directory for the original data and temporary matrices"
    )
    parser.add_argument(
        "--download", action="store_true", help="Fetch missing inputs and verify checksums"
    )
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument(
        "--proximity", action="store_true", help="Also reproduce the coronal proximity analysis"
    )
    mode.add_argument(
        "--check-only", action="store_true", help="Compare the existing estimates with the article"
    )
    parser.add_argument(
        "--workers", type=int, default=2, choices=[1, 2, 3], help="Concurrent cell types"
    )
    parser.add_argument("--output", type=Path, default=here / "results")
    args = parser.parse_args()
    root = args.folder.resolve()
    out = args.output.resolve()
    out.mkdir(exist_ok=True, parents=True)
    acquire(root, args.download)
    if not args.check_only:
        train(root, out, args.workers, args.proximity)
    from figures import draw

    check(root, out)
    draw(out)


if __name__ == "__main__":
    main()
