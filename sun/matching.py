"""Spatial labels for the near and far groups in Sun et al., Figure 4a."""

from itertools import pairwise

import h5py
import numpy as np
from prepare import labels
from scipy.spatial import Delaunay, cKDTree

# The seven distances printed in the authors' notebook 5B, used only for verification.
REFERENCE = {
    "CC/ACO": 24.887910095931538,
    "CTX_L1/MEN": 25.91425280674148,
    "CTX_L2/3": 24.04649324744985,
    "CTX_L4/5/6": 27.243990001598508,
    "STR_CP/ACB": 21.6499141249257,
    "STR_LS/NDB": 20.355186196238336,
    "VEN": 17.863153902391776,
}


def sections(path, targets):
    """Keep contiguous mouse sections and the released ordering within each stratum."""
    with h5py.File(path) as f:
        names, mid = labels(f, "mouse_id")
        types, cell = labels(f, "celltype")
        regions, region = labels(f, "subregion")
        xy = f["obsm/spatial"][:]
    edges = np.r_[0, np.flatnonzero(np.diff(mid)) + 1, len(mid)]
    if len(edges) != len(names) + 1 or len(np.unique(mid[edges[:-1]])) != len(names):
        raise ValueError("The input must have one contiguous block per mouse.")
    if not set(targets) <= set(types) or set(regions) != set(REFERENCE):
        raise ValueError("Check cell types and subregion labels")
    blocks = []
    for a, b in pairwise(edges):
        sub = region[a:b]
        ct = cell[a:b]
        areas = [np.flatnonzero(sub == i) for i in range(len(regions))]
        strata = []
        for j, name in enumerate(types):
            if name in targets:
                for r, area in enumerate(areas):
                    ix = area[ct[area] == j]
                    if len(ix):
                        strata.append((r, ix))
        blocks.append((a, b, areas, strata))
    return xy, cell, types, regions, blocks


def cutoffs(xy, regions, blocks):
    rows = []
    for r, region in enumerate(regions):
        medians = []
        for start, _, areas, _ in blocks:
            points = xy[start + areas[r]]
            if len(points) < 3:
                continue
            ptr, neighbors = Delaunay(points).vertex_neighbor_vertices
            delta = points[np.repeat(np.arange(len(points)), np.diff(ptr))] - points[neighbors]
            lengths = np.linalg.norm(delta, axis=1)
            medians.append(np.median(lengths[lengths > 0]))
        rows.append(
            {
                "subregion": region,
                "mice": len(medians),
                "distance": np.mean(medians),
                "notebook_5b": REFERENCE[region],
            }
        )
    return rows


def select_groups(distances, threshold):
    """Choose farthest controls. Retain the empty-pool behaviour of notebook 5B."""
    near = np.flatnonzero(distances < threshold)
    pool = np.flatnonzero(distances >= threshold)
    if not len(near) or 0 < len(pool) < len(near):
        return near[:0], pool[:0]
    if not len(pool):
        return near, pool
    return near, pool[farthest(distances[pool], len(near))]


def shuffle_positions(points, areas, seed):
    result = points.copy()
    for area in areas:
        # Notebook 5B resets the same generator for each mouse and subregion.
        result[area] = points[np.random.RandomState(seed).permutation(area)]
    return result


def near_far(data, radii, seed=None):
    """Query within a mouse, then match within target type, mouse and subregion."""
    xy, cell, types, _, blocks = data
    assignments = np.zeros((len(types), len(cell)), dtype=np.int8)
    for start, stop, areas, strata in blocks:
        points = xy[start:stop]
        if seed is not None:
            points = shuffle_positions(points, areas, seed)
        for k in range(len(types)):
            source = points[cell[start:stop] == k]
            if len(source) < 2:
                continue
            tree = cKDTree(source)
            dist = tree.query(points, k=1)[0]
            same = np.flatnonzero(dist == 0)
            dist[same] = tree.query(points[same], k=2)[0][:, 1]
            for r, ix in strata:
                near, far = select_groups(dist[ix], radii[r])
                assignments[k, start + ix[near]] = 1
                assignments[k, start + ix[far]] = -1
    return assignments


def farthest(x, n):
    """Resolve boundary ties in the NumPy 1.22 order for finite nonnegative distances.

    See https://github.com/numpy/numpy/blob/v1.22.4/numpy/core/src/npysort/selection.c.src
    """
    if not len(x):
        return np.array([], dtype=int)
    k = len(x) - n
    idx = np.argpartition(x, k)
    if k == 0 or x[idx[:k]].max() < x[idx[k]]:
        return idx[k:]
    if k < 3:
        ids = list(range(len(x)))
        for j in range(k):
            m = min(range(j, len(ids)), key=lambda i: x[ids[i]])
            ids[m], ids[j] = ids[j], ids[m]
        return np.asarray(ids[k:])
    if n == 1:
        return np.array([len(x) - 1 - np.argmax(x[::-1])])
    a = list(enumerate(x.tolist()))
    l, r = 0, len(a) - 1
    while r - l >= 2:
        mid = (l + r) // 2
        for i, j in [(r, mid), (r, l), (l, mid)]:
            if a[i][1] < a[j][1]:
                a[i], a[j] = a[j], a[i]
        a[l + 1], a[mid] = a[mid], a[l + 1]
        pivot = a[l][1]
        i, j = l + 2, r - 1
        while True:
            while a[i][1] < pivot:
                i += 1
            while a[j][1] > pivot:
                j -= 1
            if i > j:
                break
            a[i], a[j] = a[j], a[i]
            i += 1
            j -= 1
        a[l], a[j] = a[j], a[l]
        if j == k:
            break
        if j > k:
            r = j - 1
        else:
            l = i
    if r == l + 1 and a[r][1] < a[l][1]:
        a[l], a[r] = a[r], a[l]
    result = np.array([v[0] for v in a[k:]])
    assert np.array_equal(np.sort(x[result]), np.sort(x[idx[k:]]))
    return result
