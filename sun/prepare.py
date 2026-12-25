"""Read the released coronal sections and apply the original SpatialSmooth transform."""

import itertools

import h5py
import numpy as np
from scipy.sparse import csr_matrix
from scipy.spatial import cKDTree


def transition(xy, k):
    n = len(xy)
    size = min(k + 1, n)
    idx = cKDTree(xy).query(xy, k=size)[1]
    # Squidpy 1.2.3 used (neighbour, query). The diagonal is included.
    row = idx.ravel()
    col = np.repeat(np.arange(n), size)
    A = csr_matrix((1.0 / np.bincount(row, minlength=n)[row], (row, col)), shape=(n, n))
    assert np.allclose(A.sum(1), 1) and np.all(A.diagonal() > 0)
    return A


def propagate(x, A):
    y = x
    for t in range(1, 31):
        z = 0.8 * (A @ y) + (1 - 0.8) * x
        if not np.any((np.abs(z - y) > 0.01 * np.abs(y)) & (y != 0)):
            return z, t
        y = z
    return y, 30


def smooth(x, xy, k=20):
    if len(x) == 1:
        return x, 0
    return propagate(x, transition(xy, k))


def labels(f, name):
    col = f["obs"][name]
    indices = col["codes"][:]
    if indices.min() < 0:
        raise ValueError(f"Missing {name} assignment")
    return col["categories"].asstr()[:], indices


def prepare(path, scratch):
    """Keep the original row order and cache only normalized counts for this run."""
    mice = []
    with h5py.File(path) as f:
        names, mid = labels(f, "mouse_id")
        types, ct = labels(f, "celltype")
        regions, region = labels(f, "region")
        slides, slide = labels(f, "slide_id")
        genes = f["var/_index"].asstr()[:]
        xy = f["obsm/spatial"][:]
        ages = f["obs/age"][:]
        edges = np.r_[0, np.flatnonzero(np.diff(mid)) + 1, len(mid)]
        if len(edges) != len(names) + 1 or len(np.unique(mid[edges[:-1]])) != len(names):
            raise ValueError("The input must have one contiguous block per mouse.")
        for i, (start, end) in enumerate(itertools.pairwise(edges)):
            s = slice(start, end)
            if np.ptp(ages[s]) or np.ptp(slide[s]):
                raise ValueError("Age and slide must be constant within a mouse.")
            mice.append(
                {
                    "mouse": names[mid[start]],
                    "age": ages[start],
                    "slide": slides[slide[start]],
                    "cells": end - start,
                }
            )
            volume = f["obs/volume"][s]
            counts = f["X"][s]
            if np.any(volume <= 0) or np.any(counts.sum(1) <= 0):
                raise ValueError("Empty cell or nonpositive volume")
            counts /= volume[:, None]
            counts /= counts.sum(1, keepdims=True) / 250.0
            np.log1p(counts, out=counts)
            for c in range(len(types)):
                select = ct[s] == c
                if not select.any():
                    raise ValueError(f"No {types[c]} cells in mouse {mice[-1]['mouse']}")
                np.save(scratch / f"{i}_{c}.npy", counts[select])
    return {
        "mice": mice,
        "types": types,
        "genes": genes,
        "xy": xy,
        "ct": ct,
        "regions": regions,
        "region": region,
        "edges": edges,
    }
