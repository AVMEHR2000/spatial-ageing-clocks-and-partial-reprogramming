"""Apply the coronal SpatialSmooth clocks to the three other Sun et al. cohorts."""

import argparse
from itertools import pairwise
from pathlib import Path

# run limits BLAS threads before NumPy is imported.
from run import acquire, here  # isort: skip

import h5py
import numpy as np
from check import read, table, write
from prepare import labels, smooth

# Display names in Supplementary Table 12 and their identifiers in the H5AD files.
COHORTS = {
    "2e": ("aging_sagittal", {"Old": "old", "Young": "young"}),
    "3d": (
        "exercise",
        {
            "Old Exercise": "old_exercise",
            "Old Sedentary": "old_control",
            "Young Sedentary": "young_control",
        },
    ),
    "3e": (
        "reprogramming",
        {
            "Old OSKM": "old_treatment",
            "Old Control": "old_notreatment",
            "Young Control": "young_notreatment",
        },
    ),
}


def coefficients(rows, genes, types):
    """Match gene names before applying slopes in normalized expression units."""
    terms = {row["term"]: row for row in rows}
    if (
        len(terms) != len(rows)
        or len(set(genes)) != len(genes)
        or set(terms) != {*genes, "(intercept)"}
    ):
        raise ValueError("Prediction parameters and expression genes must match one to one")
    return {
        ct: (np.array([float(terms[g][ct]) for g in genes]), float(terms["(intercept)"][ct]))
        for ct in types
    }


def control_offset(panel, groups, ages):
    # Notebook 4A averages the distinct ages in each old group.
    if panel != "3e":
        return 0.0
    treated = np.unique(ages[groups == "old_treatment"])
    control = np.unique(ages[groups == "old_notreatment"])
    return treated.mean() - control.mean()


def restrict_panel(counts, keep):
    """Renormalize retained linear expression and preserve cells with zero counts."""
    x = counts[:, keep]
    total = x.sum(axis=1, keepdims=True)
    return np.log1p(250 * x / np.where(total > 0, total, 1.0))


def predict(path, panel, selected, params, training_ids, regional=None, *, panel_genes=None):
    key, arms = COHORTS[panel]
    with h5py.File(path) as f:
        names, mid = labels(f, "mouse_id")
        types, ct = labels(f, "celltype")
        cohorts, cid = labels(f, "cohort")
        if regional is not None:
            regions, rid = labels(f, "region")
        genes = f["var/_index"].asstr()[:]
        if panel_genes is not None:
            keep = np.isin(genes, panel_genes)
            genes = genes[keep]
            if len(genes) != len(panel_genes) or set(genes) != set(panel_genes):
                raise ValueError("Incomplete gene panel")
        ages = f["obs/age"][:]
        xy = f["obsm/spatial"][:]
        starts = np.r_[0, np.flatnonzero(np.diff(mid)) + 1, len(mid)]
        if len(starts) != len(names) + 1 or len(np.unique(mid[starts[:-1]])) != len(names):
            raise ValueError("Expected one contiguous block per mouse")
        if training_ids.intersection(names):
            raise ValueError("Mouse shared with the training cohort")
        groups = np.where(ages < 10, "young", "old") if panel == "2e" else cohorts[cid]
        if set(groups) != set(arms.values()):
            raise ValueError("Unexpected group labels")
        offset = control_offset(panel, groups, ages)
        models = coefficients(params, genes, selected)
        rows = []
        values = {(group, name): {} for group in arms.values() for name in selected}
        for start, stop in pairwise(starts):
            block = slice(start, stop)
            mouse, group = names[mid[start]], groups[start]
            if np.ptp(ages[block]) or not np.all(groups[block] == group):
                raise ValueError(f"Inconsistent age or treatment for mouse {mouse}")
            x = f["X"][block]
            volume = f["obs/volume"][block]
            if np.any(volume <= 0) or np.any(x.sum(axis=1) <= 0):
                raise ValueError("Empty cell or nonpositive volume")
            x /= volume[:, None]
            if panel_genes is None:
                x /= x.sum(axis=1, keepdims=True) / 250.0
                np.log1p(x, out=x)
            else:
                x = restrict_panel(x, keep)
            for name, (beta, intercept) in models.items():
                mask = ct[block] == list(types).index(name)
                if not mask.any():
                    raise ValueError(f"Missing {name} cells in mouse {mouse}")
                z, _ = smooth(x[mask], xy[block][mask])
                adjustment = offset if group == "old_notreatment" else 0.0
                scores = z @ beta + intercept + adjustment
                if not np.isfinite(scores).all():
                    raise ValueError("Nonfinite predictions")
                values[group, name][mouse] = scores
                if regional is not None:
                    # Preserve the whole-section neighbourhoods. Split only the predictions.
                    region_codes = rid[block][mask]
                    for j, region in enumerate(regions):
                        key_region = (group, name, region)
                        regional.setdefault(key_region, {})[mouse] = scores[region_codes == j]
                rows.append(
                    {
                        "dataset": key,
                        "mouse": mouse,
                        "group": group,
                        "age": ages[start],
                        "cell_type": name,
                        "cells": len(scores),
                        "adjustment": adjustment,
                        "median_prediction": np.median(scores),
                    }
                )
            print(key, mouse, stop, flush=True)
    return rows, values


def resample(blocks, draws):
    """Each draw counts whole mice. Repeated mice contribute all their cells each time."""
    patterns, inverse = np.unique(draws, axis=0, return_inverse=True)
    medians = []
    for counts in patterns:
        pooled = np.concatenate([block for block, n in zip(blocks, counts) for _ in range(n)])
        medians.append(np.median(pooled))
    return np.array(medians)[inverse]


def summarize(by_mouse, rng):
    blocks = [by_mouse[mouse] for mouse in sorted(by_mouse)]
    n = len(blocks)
    draws = rng.multinomial(n, np.full(n, 1 / n), size=1000)
    return np.median(np.concatenate(blocks)), resample(blocks, draws)


def compare(values, references):
    rng = np.random.default_rng(2025)
    results = []
    for panel, _, comparison, ct, ref, lo, hi in references:
        _, arms = COHORTS[panel]
        a, b = [values[arms[label], ct] for label in comparison.split(" vs ")]
        if a.keys() & b.keys():
            raise ValueError("Overlapping comparison groups")
        first, boot_a = summarize(a, rng)
        second, boot_b = summarize(b, rng)
        diff = first - second
        low, high = np.quantile(boot_a - boot_b, [0.025, 0.975])
        results.append(
            {
                "panel": panel,
                "cell_type": ct,
                "comparison": comparison,
                "mice1": len(a),
                "mice2": len(b),
                "cells1": sum(map(len, a.values())),
                "cells2": sum(map(len, b.values())),
                "months": diff,
                "published": ref,
                "match_3sf": float(f"{diff:.3g}") == float(ref),
                "low": low,
                "high": high,
                "paper_low": lo,
                "paper_high": hi,
            }
        )
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, help="Directory for the original H5AD and ZIP files")
    parser.add_argument("--download", action="store_true", help="Download missing files")
    parser.add_argument(
        "--models",
        type=Path,
        default=here / "results",
        help="Directory containing mice.csv and transfer_parameters.csv from run.py",
    )
    parser.add_argument("--output", type=Path, default=here / "results")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    params = read(args.models, "transfer_parameters")
    training_ids = {row["mouse"] for row in read(args.models, "mice")}
    acquire(args.folder, args.download, "cohort_inputs.json")
    reference = table(args.folder, 12, 1)[1:]
    predictions, contrasts = [], []
    for panel, (key, _) in COHORTS.items():
        rows = [r for r in reference if r[0] == panel]
        selected = list(dict.fromkeys(r[3] for r in rows))
        mouse_rows, values = predict(
            args.folder / f"{key}.h5ad", panel, selected, params, training_ids
        )
        predictions.extend(mouse_rows)
        contrasts.extend(compare(values, rows))
    write(args.output / "transfer_mice.csv", predictions)
    write(args.output / "contrasts.csv", contrasts)
    print(
        sum(r["match_3sf"] for r in contrasts),
        "of",
        len(contrasts),
        "differences match Table S12 to three significant figures",
    )
    from plot_transfer import draw

    draw(args.output)


if __name__ == "__main__":
    main()
