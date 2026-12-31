"""Reproduce the published estimates including the empty comparison pool edge case."""

from common import np, sys, CACHE, save, meta, level, table
from neighbors import targets, graph_path
from scipy.special import stdtr


def acceleration(key, d):
    scores = d["pred"].copy()
    if key == "aging_coronal":
        scores[:] = np.nan
        for c in range(len(d["celltype_levels"])):
            with np.load(CACHE / f"cv_spatial_{c}.npz") as a:
                scores[a["ix"]] = a["pred"]
    group = d["celltype"].astype(int) + len(d["celltype_levels"]) * d["mouse_id"].astype(int)
    valid = np.isfinite(scores)
    means = np.bincount(
        group[valid], weights=scores[valid], minlength=group.max() + 1
    ) / np.maximum(1, np.bincount(group[valid], minlength=group.max() + 1))
    return scores - means[group]


def stat(a, b, minimum):
    n, m = len(a), len(b)
    if n == 0 or m == 0 or n + m <= 2:
        return np.nan, np.nan, np.nan
    diff = np.mean(a) - np.mean(b)
    ss = n * np.var(a) + m * np.var(b)
    if ss <= 0:
        return np.nan, np.nan, np.nan
    t = diff / np.sqrt(ss / (n + m - 2) * (1 / n + 1 / m))
    p = 2 * stdtr(n + m - 2, -abs(t))
    effect = diff / np.sqrt(ss / (n + m)) if min(n, m) > minimum else np.nan
    return t, p, effect


def analyze(key, d, z, variant, where=None, minimum=50, effectors=None):
    labels = np.load(graph_path(key, variant), mmap_mode="r")
    rows = []
    for i, eff in enumerate(d["celltype_levels"]):
        if effectors is not None and eff not in effectors:
            continue
        pos = np.flatnonzero(labels[i])
        if where is not None:
            pos = pos[where[pos]]
        ct = d["celltype"][pos]
        for j, tgt in enumerate(d["celltype_levels"]):
            if tgt not in targets:
                continue
            ix = pos[ct == j]
            near = ix[labels[i, ix] == 1]
            far = ix[labels[i, ix] == -1]
            a = z[near]
            b = z[far]
            t, p, e = stat(a[np.isfinite(a)], b[np.isfinite(b)], minimum)
            rows.append(
                dict(effector=eff, target=tgt, near=len(near), far=len(far), t=t, p=p, effect=e)
            )
    return rows


def aggregate(rows):
    by = {}
    for r in rows:
        acc = by.setdefault(r["effector"], [])
        if np.isfinite(r["effect"]):
            acc.append(r["effect"])
    return {k: np.mean(v) if v else np.nan for k, v in by.items()}


def main(key):
    d = meta(key)
    z = acceleration(key, d)
    rows = analyze(key, d, z, "main")
    effects = aggregate(rows)
    print(
        key,
        "T",
        effects.get("T cell"),
        "NSC",
        effects.get("NSC"),
        "neuroblast",
        effects.get("Neuroblast"),
    )
    if key == "aging_coronal":
        compare = {(a, b): [t, p, e, n] for a, b, t, p, e, n in table(14)[1:]}
        for r in rows:
            t, p, e, n = compare[r["effector"], r["target"]]
            r.update(paper_near=n, paper_t=t, paper_p=p, paper_effect=e)
        print(
            "count matches",
            sum(r["near"] == r["paper_near"] for r in rows),
            "unmatched",
            sum(r["near"] - r["far"] for r in rows),
        )
        for k in ["t", "p", "effect"]:
            print(
                k,
                "valid",
                sum(r["paper_" + k] != None for r in rows),
                "maximum absolute difference",
                max(
                    abs(r[k] - r["paper_" + k])
                    for r in rows
                    if isinstance(r["paper_" + k], (int, float))
                ),
            )
    save(key + "_proximity", rows)
    recs = [dict(scope="all", cell_type=ct, effect=e) for ct, e in effects.items()]
    if key in ("exercise", "reprogramming"):
        group = level(d, "cohort", slice(None))
        ctrl = ~np.isin(group, ["old_exercise", "old_treatment", "lps"])
        scopes = [("control", ctrl)] + [(s, group == s) for s in np.unique(group)]
        for label, include in scopes:
            eff = aggregate(
                analyze(
                    key,
                    d,
                    z,
                    "main",
                    include,
                    50 if label == "control" else 10,
                    ["NSC", "T cell", "Neuroblast"],
                )
            )
            recs.extend(dict(scope=label, cell_type=ct, effect=e) for ct, e in eff.items())
    save(key + "_effects", recs)


if __name__ == "__main__":
    for key in sys.argv[2:] or ["aging_coronal", "aging_sagittal", "exercise", "reprogramming"]:
        main(key)
