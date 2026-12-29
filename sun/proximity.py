"""Reproduce the coronal proximity analysis in Figure 4a–c and Tables S14 and S15."""

from concurrent.futures import ThreadPoolExecutor

import numpy as np
from check import table, write
from matching import cutoffs, near_far, sections
from scipy.special import stdtr


def center_predictions(scores, cell, blocks):
    """Age acceleration in notebook 5B is relative to each mouse and cell type."""
    if len(scores) != len(cell) or not np.isfinite(scores).all():
        raise ValueError("Expected one finite prediction per cell")
    z = np.empty(len(scores), dtype=float)
    for start, stop, _, _ in blocks:
        types = cell[start:stop]
        avg = np.bincount(types, weights=scores[start:stop]) / np.maximum(1, np.bincount(types))
        z[start:stop] = scores[start:stop] - avg[types]
    return z


def statistics(near, far):
    """Equal-variance t test and the study's pooled population SD for effect sizes."""
    n, m = len(near), len(far)
    if n == 0 or m == 0 or n + m <= 2:
        return np.nan, np.nan, np.nan
    diff = np.mean(near) - np.mean(far)
    ss = n * np.var(near) + m * np.var(far)
    if ss <= 0:
        return np.nan, np.nan, np.nan
    t = diff / np.sqrt(ss / (n + m - 2) * (1 / n + 1 / m))
    p = 2 * stdtr(n + m - 2, -abs(t))
    effect = diff / np.sqrt(ss / (n + m)) if min(n, m) > 50 else np.nan
    return t, p, effect


def comparisons(labels, scores, cell, types, targets):
    rows = []
    means = {}
    for effector, values in zip(types, labels, strict=True):
        pos = np.flatnonzero(values)
        ct = cell[pos]
        effects = []
        for j, target in enumerate(types):
            if target not in targets:
                continue
            ix = pos[ct == j]
            a = scores[ix[values[ix] == 1]]
            b = scores[ix[values[ix] == -1]]
            t, p, effect = statistics(a, b)
            if np.isfinite(effect):
                effects.append(effect)
            rows.append(
                {
                    "effector": effector,
                    "target": target,
                    "near": len(a),
                    "far": len(b),
                    "t": t,
                    "p": p,
                    "effect": effect if np.isfinite(effect) else None,
                }
            )
        means[effector] = np.mean(effects) if effects else np.nan
    return rows, means


def check_pairs(root, rows):
    reference = {(e, t): (n, stat, p, effect) for e, t, stat, p, effect, n in table(root, 14)[1:]}
    pairs = {(r["effector"], r["target"]) for r in rows}
    if set(reference) != pairs or len(rows) != len(pairs):
        raise ValueError("Unexpected effector and target combinations")
    for row in rows:
        key = (row["effector"], row["target"])
        n, t, p, effect = reference[key]
        row.update(paper_count=n, paper_t=t, paper_p=p, paper_effect=effect)
        row["count_matches"] = row["near"] == n
        row["test_matches"] = abs(row["t"] - t) < 1e-8 and np.isclose(
            row["p"], p, atol=0, rtol=1e-8
        )
        row["effect_matches"] = (
            row["effect"] is None
            if effect is None
            else row["effect"] is not None and abs(row["effect"] - effect) < 1e-8
        )
    for key in ["count_matches", "test_matches", "effect_matches"]:
        print("Table S14", key, sum(r[key] for r in rows), "of", len(rows), flush=True)


def summarize(root, observed, permutations):
    reference = {
        name: value
        for name, value, _, cohort in table(root, 15, 1)[1:]
        if cohort == "Coronal (all sections)"
    }
    summary = []
    for name, effect in observed.items():
        values = [r["effect"] for r in permutations if r["effector"] == name]
        lo, median, hi = np.nanquantile(values, [0.025, 0.5, 0.975])
        paper = reference.get(name)
        summary.append(
            {
                "effector": name,
                "mean_effect": effect,
                "paper_mean": paper,
                "mean_matches": None if paper is None else abs(effect - paper) < 1e-8,
                "permuted_median": median,
                "permuted_low": lo,
                "permuted_high": hi,
            }
        )
    return summary


def reproduce(root, out, predicted, workers):
    targets = table(root, 10)[0][1:]
    data = sections(root / "aging_coronal.h5ad", targets)
    xy, cell, types, regions, blocks = data
    scores = center_predictions(predicted, cell, blocks)
    distances = cutoffs(xy, regions, blocks)
    write(out / "proximity_distances.csv", distances)
    radii = [r["distance"] for r in distances]
    rows, observed = comparisons(near_far(data, radii), scores, cell, types, targets)
    check_pairs(root, rows)
    write(out / "proximity.csv", rows)
    print("Pairs with unequal counts", sum(r["near"] != r["far"] for r in rows), flush=True)

    def shuffle(seed):
        labels = near_far(data, radii, seed)
        _, means = comparisons(labels, scores, cell, types, targets)
        print("Permutation seed", seed, flush=True)
        return [{"seed": seed, "effector": name, "effect": value} for name, value in means.items()]

    seeds = np.random.RandomState(444).randint(0, 50000, size=20)
    with ThreadPoolExecutor(max_workers=workers) as pool:
        permutations = [r for result in pool.map(shuffle, seeds) for r in result]
    write(out / "proximity_permutations.csv", permutations)
    write(out / "proximity_summary.csv", summarize(root, observed, permutations))
    from plot_proximity import draw

    draw(out)
