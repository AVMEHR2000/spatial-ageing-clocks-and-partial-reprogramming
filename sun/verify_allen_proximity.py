"""Check the proximity results directly with a BallTree and within-section means."""

import argparse
import json
from pathlib import Path

import numpy as np
from check import read
from matching import farthest
from sklearn.neighbors import BallTree


def direct(data, cutoffs, scope, score, include_cohort, source):
    """Use the source notebook's search and matching, with both tie rules."""
    keep = ~data["lps"] if scope == "controls" else np.ones(len(data["cell"]), bool)
    sections = {}
    for i in np.flatnonzero(keep):
        key = (data["donor_id"][i], data["slice"][i])
        if include_cohort:
            key += (data["lps"][i],)
        sections.setdefault(key, []).append(i)
    types = data["types"]
    t = list(types).index(source)
    near = [[] for _ in types]
    far = [[] for _ in types]
    alternate = [[] for _ in types]
    cross = 0
    for indices in sections.values():
        sub = np.array(indices)
        sources = sub[data["cell"][sub] == t]
        if len(sources) < 2:
            continue
        tree = BallTree(data["xy"][sources], leaf_size=2)
        dist, idx = tree.query(data["xy"][sub], k=2)
        col = (dist[:, 0] == 0).astype(int)
        at = (np.arange(len(sub)), col)
        distances = dist[at]
        other = data["lps"][sources[idx[at]]] != data["lps"][sub]
        for j in range(len(types)):
            ids = np.flatnonzero(data["cell"][sub] == j)
            if not len(ids):
                continue
            raw = data[score][sub[ids]]
            values = raw - np.mean(raw)
            regions = data["region"][sub[ids]]
            for region, limit in cutoffs.items():
                a = (regions == region) & (distances[ids] < limit)
                n = int(a.sum())
                if n == 0:
                    continue
                pool = np.flatnonzero((regions == region) & ~a)
                if 0 < len(pool) < n:
                    continue
                if len(pool):
                    # Only the historical ordering of exact ties is shared
                    # with the main calculation. Compare native NumPy too.
                    d = distances[ids[pool]]
                    selected = pool[farthest(d, n)]
                    alternate[j].extend(values[pool[np.argpartition(d, -n)[-n:]]])
                    far[j].extend(values[selected])
                near[j].extend(values[a])
                cross += int(other[ids[a]].sum())
    results = {}
    for name, x, y, z in zip(types, near, far, alternate, strict=True):
        n, m = len(x), len(y)
        value = native = None
        if n > 50 and m > 50:
            scale = np.sqrt((n * np.var(x) + m * np.var(y)) / (n + m))
            value = (np.mean(x) - np.mean(y)) / scale
            scale2 = np.sqrt((n * np.var(x) + m * np.var(z)) / (n + m))
            native = (np.mean(x) - np.mean(z)) / scale2
        results[name] = (n, m, value, native)
    return results, cross


def verify(cache, out):
    with np.load(cache / "allen_scores.npz", allow_pickle=False) as f:
        data = dict(f)
    cutoffs = json.loads(Path(__file__).with_name("allen_distances.json").read_text())
    pairs = read(out, "allen_proximity_pairs")
    membership = read(out, "allen_proximity_membership")
    for scope, score in [
        ("all", "shared"),
        ("all", "separate"),
        ("controls", "shared"),
        ("controls", "separate"),
        ("controls", "controls_only"),
    ]:
        key = "shared" if scope == "all" and score == "shared" else "separate"
        errors = []
        changes = []
        for source in data["types"]:
            reported = sum(
                int(r["near_cross_cohort"]) for r in membership if r["effector"] == source
            )
            expected = {
                r["target"]: r
                for r in pairs
                if r["effector"] == source
                and r["scope"] == scope
                and r["prediction"] == score
                and r["matching"] == r["centering"] == key
            }
            observed, cross = direct(data, cutoffs, scope, score, key == "separate", source)
            if expected.keys() != observed.keys() or cross != (reported if key == "shared" else 0):
                raise ValueError(f"Check target types and nearest {source} identities")
            for target, (n, m, value, native) in observed.items():
                row = expected[target]
                if (n, m) != (int(row["near"]), int(row["far"])) or (value is None) != (
                    row["effect"] == ""
                ):
                    raise ValueError(f"Check membership for {target} near {source}")
                if value is not None:
                    errors.append(abs(value - native))
                    if np.sign(value) != np.sign(native):
                        changes.append((source, target))
                    np.testing.assert_allclose(value, float(row["effect"]), atol=1e-10, rtol=0)
        print(
            scope,
            score,
            "verified 100 pairs,",
            len(errors),
            "eligible;",
            "native NumPy",
            np.__version__,
            "max change",
            max(errors),
            "sign changes",
            changes,
            flush=True,
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path)
    parser.add_argument("--output", type=Path, default=Path(__file__).resolve().parent / "results")
    args = parser.parse_args()
    verify(args.cache, args.output)
