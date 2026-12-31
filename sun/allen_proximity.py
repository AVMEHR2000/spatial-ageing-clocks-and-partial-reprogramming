"""Reconstruct the two Allen entries in Table S15 and test section grouping."""

import argparse
import json
from itertools import product
from pathlib import Path

from run import acquire, here  # isort: skip

import numpy as np
from check import table, write
from matching import select_groups
from proximity import statistics
from scipy.spatial import cKDTree

from allen import TYPES, partition

KEYS = ("shared", "separate")


def load_scores(cache):
    with np.load(cache / "allen_scores.npz", allow_pickle=False) as f:
        d = dict(f)
    if list(d["types"]) != list(TYPES) or len(d["cell"]) != 663592:
        raise ValueError("Check Allen score inputs")
    d.pop("types")
    if len({len(v) for v in d.values()}) != 1 or not np.array_equal(
        np.isfinite(d["controls_only"]), ~d["lps"]
    ):
        raise ValueError("Check row alignment and projection scope")
    return d


def published(root):
    refs = {}
    for sheet, scope in [(1, "all"), (2, "controls")]:
        (value,) = [
            r[1]
            for r in table(root, 15, sheet)[1:]
            if r[0] == "T cell" and r[3].startswith("Allen et al.")
        ]
        refs[scope] = value
    return refs


def groups(d, key):
    return partition(d["donor_id"], d["slice"], d["lps"], key)


def center(scores, cell, group):
    """Subtract the mean within one target cell type and section key."""
    if not np.isfinite(scores).all():
        raise ValueError("Missing predicted age in selected cohort")
    ix = group * len(TYPES) + cell
    sums = np.bincount(ix, weights=scores)
    return scores - sums[ix] / np.bincount(ix)[ix]


def nearest(points, source):
    """Return shortest distances and source indices, excluding a zero first distance."""
    distances, indices = cKDTree(points[source]).query(points, k=2)
    which = (distances[:, 0] == 0).astype(int)
    row = np.arange(len(points))
    return distances[row, which], source[indices[row, which]]


def assign(d, group, cutoffs):
    """Use the region of the target for the threshold and far group."""
    if set(np.unique(d["region"])) != set(cutoffs):
        raise ValueError("Unexpected Allen region labels")
    n = len(d["cell"])
    labels = np.zeros((len(TYPES), n), dtype=np.int8)
    cross = np.zeros_like(labels, dtype=bool)
    for k in np.unique(group):
        ids = np.flatnonzero(group == k)
        points = d["xy"][ids]
        cells = d["cell"][ids]
        treated = d["lps"][ids]
        regions = d["region"][ids]
        strata = []
        for region, radius in cutoffs.items():
            area = np.flatnonzero(regions == region)
            for ct in np.unique(cells[area]):
                strata.append((area[cells[area] == ct], radius))
        for effector in range(len(TYPES)):
            source = np.flatnonzero(cells == effector)
            # Notebook 5E requires two potential sources even for other target types.
            if len(source) < 2:
                continue
            distance, neighbour = nearest(points, source)
            for ix, radius in strata:
                a, b = select_groups(distance[ix], radius)
                near = ix[a]
                labels[effector, ids[near]] = 1
                labels[effector, ids[ix[b]]] = -1
                cross[effector, ids[near]] = treated[near] != treated[neighbour[near]]
    return labels, cross


def membership(d, shared, separate):
    """Count assignments, not unique cells. Each cell has one label per effector."""
    first, cross = shared
    second, other = separate
    if other.any():
        raise ValueError("Unexpected cross-cohort neighbour in a separate section")
    rows = []
    for i, source in enumerate(TYPES):
        for j, target in enumerate(TYPES):
            take = d["cell"] == j
            a, b = first[i, take], second[i, take]
            same = cross[i, take]
            treated = d["lps"][take]
            rows.append(
                {
                    "effector": source,
                    "target": target,
                    "near_shared": int((a == 1).sum()),
                    "far_shared": int((a == -1).sum()),
                    "near_separate": int((b == 1).sum()),
                    "far_separate": int((b == -1).sum()),
                    "lost_near": int(((a == 1) & (b != 1)).sum()),
                    "gained_near": int(((a != 1) & (b == 1)).sum()),
                    "lost_far": int(((a == -1) & (b != -1)).sum()),
                    "gained_far": int(((a != -1) & (b == -1)).sum()),
                    "near_cross_cohort": int(same.sum()),
                    "control_near_lps": int((same & ~treated).sum()),
                    "lps_near_control": int((same & treated).sum()),
                    "changed": int((a != b).sum()),
                }
            )
    return rows


def effects(cell, labels, values):
    """Near minus far, in pooled within-group SD units. Omit small groups."""
    pairs = []
    for i, name in enumerate(TYPES):
        pos = np.flatnonzero(labels[i])
        ct = cell[pos]
        for j, target in enumerate(TYPES):
            sub = pos[ct == j]
            near = values[sub[labels[i, sub] == 1]]
            far = values[sub[labels[i, sub] == -1]]
            effect = statistics(near, far)[2]
            pairs.append(
                {
                    "effector": name,
                    "target": target,
                    "near": len(near),
                    "far": len(far),
                    "effect": effect if np.isfinite(effect) else None,
                }
            )
    return pairs


def average(rows, name):
    values = [r["effect"] for r in rows if r["effector"] == name and r["effect"] is not None]
    return len(values), np.mean(values) if values else None


def summarize(rows, scenario, ref):
    result = []
    for name in TYPES:
        n, mean = average(rows, name)
        paper = ref if name == "T cell" else None
        result.append(
            {
                **scenario,
                "effector": name,
                "eligible_targets": n,
                "mean_effect": mean,
                "published": paper,
                "difference_from_paper": mean - paper if paper is not None else None,
            }
        )
    return result


def omit_donor(d, labels, values, scope):
    """Remove a donor's sections from separate graphs, conditional on fitted scores."""
    i = list(TYPES).index("T cell")
    active = np.flatnonzero(labels[i])
    rows = []
    donor_keys = sorted(set(zip(d["lps"], d["donor_id"])))
    common_ids = set(d["donor_id"][d["lps"]]) & set(d["donor_id"][~d["lps"]])
    omissions = [("LPS" if tx else "control", name) for tx, name in donor_keys]
    omissions.extend(("both", name) for name in sorted(common_ids))
    for cohort, donor in omissions:
        remove = d["donor_id"] == donor
        if cohort != "both":
            remove &= d["lps"] == (cohort == "LPS")
        pos = active[~remove[active]]
        eligible = []
        for j, target in enumerate(TYPES):
            use = pos[d["cell"][pos] == j]
            a = values[use[labels[i, use] == 1]]
            b = values[use[labels[i, use] == -1]]
            value = statistics(a, b)[2]
            if np.isfinite(value):
                eligible.append((target, value))
        # A pair selected after inspecting the full two-cohort results.
        # Report it as an exploratory diagnostic with the cutoff reapplied.
        pair_effect = None
        if scope == "all":
            source = list(TYPES).index("Neuron-MSN")
            target = list(TYPES).index("Pericyte")
            mask = (d["cell"] == target) & ~remove
            effect = statistics(
                values[mask & (labels[source] == 1)], values[mask & (labels[source] == -1)]
            )[2]
            pair_effect = effect if np.isfinite(effect) else None
        rows.append(
            {
                "scope": scope,
                "cohort": cohort,
                "pericyte_near_msn": pair_effect,
                "components": dict(eligible),
                "donor": donor,
                "removed_near": int((remove & (labels[i] == 1)).sum()),
                "eligible_targets": len(eligible),
                "targets": "|".join(name for name, _ in eligible),
                "mean_effect": np.mean([v for _, v in eligible]) if eligible else None,
            }
        )
    # Hold the target list fixed in a second summary. Restrict it to those
    # targets eligible in every single-donor omission in this scope.
    stable = set.intersection(*(set(r["components"]) for r in rows if r["cohort"] != "both"))
    for row in rows:
        components = row.pop("components")
        row["stable_targets"] = "|".join(sorted(stable))
        row["stable_mean"] = (
            np.mean([components[k] for k in sorted(stable)])
            if stable and stable <= components.keys()
            else None
        )
    return rows


def run_scope(d, scope, cutoffs, ref):
    """Vary score construction, centering and proximity assignment separately."""
    if scope == "controls":
        d = {k: v[~d["lps"]] for k, v in d.items()}
        # No section labels overlap after the control subset. The first arm
        # follows 5E, which loads existing predictions before subsetting.
        scenarios = [(p, "separate", "separate") for p in (*KEYS, "controls_only")]
    elif scope == "all":
        scenarios = list(product(KEYS, repeat=3))
    else:
        raise ValueError(scope)
    sections = {k: groups(d, k) for k in KEYS}
    if scope == "controls" and not np.array_equal(*sections.values()):
        raise ValueError("Unexpected control-only key difference")
    matches = {k: assign(d, sections[k], cutoffs) for k in sorted({s[2] for s in scenarios})}
    changes = membership(d, matches["shared"], matches["separate"]) if scope == "all" else []
    pairs, means, omissions = [], [], []
    for prediction, centering, matching in scenarios:
        scenario = {
            "scope": scope,
            "prediction": prediction,
            "centering": centering,
            "matching": matching,
        }
        values = center(d[prediction], d["cell"], sections[centering])
        labels = matches[matching][0]
        rows = effects(d["cell"], labels, values)
        pairs.extend([{**scenario, **r} for r in rows])
        means.extend(summarize(rows, scenario, ref))
        if prediction == centering == matching == "separate":
            omissions = omit_donor(d, labels, values, scope)
        print(scope, prediction, centering, matching, "T cell", average(rows, "T cell"), flush=True)
    return pairs, means, changes, omissions


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("cache", type=Path, help="Directory containing allen_scores.npz")
    parser.add_argument("--output", type=Path, default=here / "results")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    acquire(args.folder, False, "inputs.json")
    data = load_scores(args.cache)
    cutoffs = json.loads((here / "allen_distances.json").read_text())
    refs = published(args.folder)
    all_rows = run_scope(data, "all", cutoffs, refs["all"])
    controls = run_scope(data, "controls", cutoffs, refs["controls"])
    for name, a, b in zip(
        ["pairs", "means", "membership", "omissions"], all_rows, controls, strict=True
    ):
        write(args.output / f"allen_proximity_{name}.csv", a + b)


if __name__ == "__main__":
    main()
