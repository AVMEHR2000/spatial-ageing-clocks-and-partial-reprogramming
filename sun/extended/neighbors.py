"""Notebook 5A/5B matching. All matching is blind to the predicted ages."""

from common import np, sys, CACHE, save, meta, blocks, Path, table
from scipy.spatial import cKDTree, Delaunay
import json
from legacy import farthest

cutoffs = json.loads(Path(__file__).with_name("cutoffs.json").read_text())
targets = table(10)[0][1:]
seeds = np.random.RandomState(444).randint(0, 50000, size=20)


def graph_path(key, variant):
    return CACHE / f"{key}_labels_{variant}.npy"


def distance_thresholds(key, d):
    results = []
    for r, region in enumerate(d["subregion_levels"]):
        medians = []
        for _, s in blocks(d):
            xy = d["xy"][s][d["subregion"][s] == r]
            if len(xy) < 3:
                continue
            a, b = Delaunay(xy).vertex_neighbor_vertices
            delta = xy[np.repeat(np.arange(len(xy)), np.diff(a))] - xy[b]
            medians.append(np.median(np.linalg.norm(delta, axis=1)))
        results.append(
            dict(
                region=region,
                mice=len(medians),
                estimated=np.mean(medians),
                published=cutoffs[key][region],
                error=np.mean(medians) - cutoffs[key][region],
            )
        )
    save(key + "_distances", results)


def match(key, d, variant):
    out = graph_path(key, variant)
    if out.exists():
        return
    types = d["celltype_levels"]
    labels = np.zeros((len(types), len(d["age"])), dtype=np.int8)
    regs = d["subregion_levels"]
    thresholds = np.array([cutoffs[key][r] for r in regs])
    include = np.array([ct in targets for ct in types])
    for j, s in blocks(d):
        if variant == "by_batch":
            batch = d["batch_levels"][d["batch"][s.start]]
            thresholds = np.array([cutoffs[batch][r] for r in regs])
        xy = d["xy"][s].copy()
        reg = d["subregion"][s]
        cell = d["celltype"][s]
        if isinstance(variant, int):
            for r in np.unique(reg):
                ix = np.flatnonzero(reg == r)
                xy[ix] = xy[np.random.RandomState(variant).permutation(ix)]
        # Avoid repeated cell/region scans by preparing strata once.
        code = cell.astype(int) * len(regs) + reg
        order = np.argsort(code, kind="stable")
        strata = [
            i
            for i in np.split(order, np.flatnonzero(np.diff(code[order])) + 1)
            if include[cell[i[0]]]
        ]
        for k, eff in enumerate(types):
            if variant == "ring" and eff not in ("T cell", "NSC"):
                continue
            selected = np.flatnonzero(cell == k)
            if len(selected) < 2:
                continue
            tree = cKDTree(xy[selected])
            dist = tree.query(xy, k=1)[0]
            self_ids = np.flatnonzero(dist == 0)
            dist[self_ids] = tree.query(xy[self_ids], k=2)[0][:, 1]
            for ix in strata:
                threshold = thresholds[reg[ix[0]]]
                dv = dist[ix]
                if variant == "ring":
                    threshold *= 2
                    near = ix[(dv < threshold) & (dv > threshold - 15)]
                else:
                    near = ix[dv < threshold]
                n = len(near)
                if n == 0:
                    continue
                pool = ix[dv >= threshold]
                # In NumPy an empty array passes argpartition even for -n.
                # This leaves unmatched near labels in the original implementation.
                if 0 < len(pool) < n:
                    continue
                if variant == "random":
                    if len(pool) < n:
                        continue
                    far = np.random.RandomState(444).choice(pool, n, replace=False)
                elif variant == "counts":
                    if 0 < len(pool) <= n:
                        continue
                    counts = d["transcripts"][s]
                    diff = np.abs(counts[pool] - counts[near].mean())
                    far = pool[np.argpartition(diff, n)[:n]]
                else:
                    far = pool[farthest(dist[pool], n)]
                labels[k, s.start + near] = 1
                labels[k, s.start + far] = -1
    assert (labels.sum(axis=1) >= 0).all()
    np.save(out, labels)
    print(key, variant, int((labels == 1).sum()), flush=True)


if __name__ == "__main__":
    for key in sys.argv[2:] or ["aging_coronal"]:
        d = meta(key)
        match(key, d, "main")
        if key == "aging_coronal":
            match(key, d, "ring")
        distance_thresholds(key, d)
