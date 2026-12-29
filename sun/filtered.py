"""Refit the 220-gene clocks and repeat the comparisons in notebook 7B."""

import argparse
import json
from concurrent.futures import ThreadPoolExecutor
from itertools import pairwise
from pathlib import Path
from tempfile import TemporaryDirectory

from run import acquire, here  # isort: skip

import numpy as np
from check import index, read, table, write
from clocks import crossvalidate
from matching import cutoffs, near_far, sections
from prepare import prepare
from proximity import center_predictions, comparisons
from scipy.stats import norm, pearsonr, spearmanr
from sensitivity import spatial_block
from transfer import COHORTS, compare, predict, restrict_panel


def retained(genes, reference):
    """Match the exclusion list from both training scripts against Table S7."""
    excluded = json.loads((here / "excluded_genes.json").read_text())
    keep = ~np.isin(genes, excluded)
    if (
        len(genes) != len(set(genes))
        or len(excluded) != len(set(excluded))
        or set(genes[~keep]) != set(excluded)
        or len(reference) != keep.sum()
        or set(genes[keep]) != {r[0] for r in reference}
    ):
        raise ValueError("Training exclusions and Table S7 do not define the same panel")
    return keep


def gene_age(ages, means, genes, name, header, reference):
    # Table S7 uses the mean log expression before renormalization on the subset.
    col = header.index(name + "_PValue")
    positions = {g: i for i, g in enumerate(genes)}
    margin = norm.ppf(0.975) / np.sqrt(len(ages) - 3)
    results = []
    for row in reference:
        gene = row[0]
        r, p = spearmanr(ages, means[:, positions[gene]])
        low, high = np.tanh(
            np.arctanh(np.clip(r, -1 + 1e-15, 1 - 1e-15)) + np.array([-margin, margin])
        )
        errors = np.abs(np.asarray([p, r, low, high]) - row[col : col + 4])
        results.append(
            {
                "cell_type": name,
                "gene": gene,
                "mice": len(ages),
                "rho": r,
                "p": p,
                "low": low,
                "high": high,
                "published_rho": row[col + 1],
                "max_error": errors.max(),
                "matches": bool(np.all(errors < 1e-10)),
            }
        )
    return results


def fit(c, d, scratch, keep, header, reference):
    name = d["types"][c]
    ages = np.array([m["age"] for m in d["mice"]])
    blocks, means = [], []
    empty = 0
    for j, (a, b) in enumerate(pairwise(d["edges"])):
        x = np.load(scratch / f"{j}_{c}.npy", mmap_mode="r")
        means.append(x.mean(axis=0))
        # The old library size factor cancels when rescaling the retained genes.
        x = restrict_panel(np.expm1(x), keep)
        empty += np.count_nonzero(x.sum(axis=1) == 0)
        xy = d["xy"][a:b][d["ct"][a:b] == c]
        blocks.append(spatial_block(x, xy, 20))
    trends = gene_age(ages, np.array(means), d["genes"], name, header, reference)
    predictions = {}
    for h, (b, _, _) in crossvalidate(blocks, ages):
        if h is None:
            params = np.r_[b[:-2], b[-1]]
        else:
            predictions[h] = blocks[h] @ b[:-2] + b[-1]
    estimates = np.concatenate([predictions[j] for j in range(len(ages))])
    truth = np.repeat(ages, [len(x) for x in blocks])
    if not np.isfinite(estimates).all() or len(estimates) != len(truth):
        raise ValueError("Incomplete held-out predictions")
    metrics = {
        "cell_type": name,
        "mice": len(ages),
        "cells": len(truth),
        "empty_after_filter": empty,
        "r": pearsonr(truth, estimates).statistic,
        "mae_months": np.mean(abs(truth - estimates)),
    }
    print("Refitted", name, len(truth), flush=True)
    return c, estimates, params, metrics, trends


def refit(root, out, workers):
    header, *reference = table(root, 7)
    with TemporaryDirectory(dir=root, prefix="panel-") as tmp:
        scratch = Path(tmp)
        d = prepare(root / "aging_coronal.h5ad", scratch)
        keep = retained(d["genes"], reference)
        genes = d["genes"][keep]
        print("Retained", len(genes), "of", len(keep), "genes", flush=True)
        scores = np.full(len(d["ct"]), np.nan)
        jobs = np.argsort(-np.bincount(d["ct"]))
        with ThreadPoolExecutor(max_workers=workers) as pool:
            fits = sorted(
                pool.map(lambda c: fit(c, d, scratch, keep, header, reference), jobs),
                key=lambda a: a[0],
            )
    terms = [*genes, "(intercept)"]
    params = [{"term": g} for g in terms]
    for c, predictions, coef, _, _ in fits:
        scores[d["ct"] == c] = predictions
        for row, value in zip(params, coef, strict=True):
            row[d["types"][c]] = value
    trends = [r for result in fits for r in result[-1]]
    print("Table S7", sum(r["matches"] for r in trends), "of", len(trends), flush=True)
    write(out / "gene_age.csv", trends)
    write(out / "filtered_clocks.csv", [r[3] for r in fits])
    write(out / "filtered_parameters.csv", params)
    return d, scores, params, genes


def transfer(root, out, training, params, genes):
    contrasts, mice = [], []
    for panel, source in [
        ("3d", "Exercise MERFISH dataset"),
        ("3e", "Partial Reprogramming MERFISH dataset"),
    ]:
        # Sheet 4 labels its panels NA. Reuse 3d/e to identify the matching cohorts.
        refs = [(panel, *r[1:]) for r in table(root, 12, 3)[1:] if r[1] == source]
        selected = sorted({r[3] for r in refs})
        path = root / (COHORTS[panel][0] + ".h5ad")
        rows, values = predict(path, panel, selected, params, training, panel_genes=genes)
        mice.extend(rows)
        contrasts.extend(compare(values, refs))
    print(
        "Table S12 filtered",
        sum(r["match_3sf"] for r in contrasts),
        "of",
        len(contrasts),
        flush=True,
    )
    write(out / "filtered_contrasts.csv", contrasts)
    write(out / "filtered_mice.csv", mice)


def match_counts(rows, baseline, counts):
    pairs = index(rows, "effector", "target")
    original = index(baseline, "effector", "target")
    if pairs.keys() != original.keys() or any(
        r[k] != int(original[key][k]) for key, r in pairs.items() for k in ("near", "far")
    ):
        raise ValueError("The matched groups changed between gene panels")
    header, *references = counts
    for r in rows:
        r.update(S16_count=None, S16_matches=None)
    for label, *values in references:
        name = label.removeprefix('Number "Near" ')
        for target, n in zip(header[1:], values, strict=True):
            r = pairs[name, target]
            r["S16_count"] = n
            r["S16_matches"] = r["near"] == n
    return rows


def neighbourhoods(root, out, baseline, d, predicted):
    targets = table(root, 10)[0][1:]
    data = sections(root / "aging_coronal.h5ad", targets)
    xy, cell, types, regions, blocks = data
    if not np.array_equal(cell, d["ct"]) or not np.array_equal(types, d["types"]):
        raise ValueError("Mismatched cell type ordering")
    scores = center_predictions(predicted, cell, blocks)
    radii = [r["distance"] for r in cutoffs(xy, regions, blocks)]
    rows, means = comparisons(near_far(data, radii), scores, cell, types, targets)
    rows = match_counts(rows, read(baseline, "proximity"), table(root, 16))
    print(
        "Table S16",
        sum(bool(r["S16_matches"]) for r in rows),
        "of",
        sum(r["S16_count"] is not None for r in rows),
        flush=True,
    )
    write(out / "filtered_proximity.csv", rows)
    original = index(read(baseline, "proximity_summary"), "effector")
    write(
        out / "filtered_summary.csv",
        [
            {
                "effector": name,
                "targets": sum(r["effector"] == name and r["effect"] is not None for r in rows),
                "mean_300": original[name,]["mean_effect"],
                "mean_220": value,
            }
            for name, value in means.items()
        ],
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--download", action="store_true")
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--baseline", type=Path, default=here / "results")
    parser.add_argument("--output", type=Path, default=here / "results")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    acquire(args.folder, args.download, "followup_inputs.json")
    d, scores, params, genes = refit(args.folder, args.output, args.workers)
    training = {m["mouse"] for m in d["mice"]}
    transfer(args.folder, args.output, training, params, genes)
    neighbourhoods(args.folder, args.output, args.baseline, d, scores)


if __name__ == "__main__":
    main()
