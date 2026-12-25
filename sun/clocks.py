"""Fit standardized lasso clocks with one mouse held out at a time."""

import itertools

import numpy as np
from sklearn.linear_model import lasso_path


def moments(x, y):
    """Cross-products of the expression columns, age and intercept."""
    a = np.column_stack([x, y, np.ones(len(x))])
    return a.T @ a


def center(g):
    return g[:-1, :-1] - np.outer(g[:-1, -1], g[-1, :-1]) / g[-1, -1]


def fit(g, scale, alphas):
    # In the precomputed Gram branch, sklearn uses X only for shape and dtype
    # and y only through its squared norm. Forward exact sufficient statistics.
    p = len(scale)
    norm = np.r_[scale, 1.0]
    m = center(g) / np.outer(norm, norm)
    n = int(g[-1, -1])
    y = np.zeros(n)
    y[0] = np.sqrt(max(m[-1, -1], 0))
    design = np.broadcast_to(np.float64(0), (n, p))
    _, b, _ = lasso_path(
        design,
        y,
        alphas=alphas,
        max_iter=10000,
        precompute=np.ascontiguousarray(m[:-1, :-1]),
        Xy=m[:-1, -1].copy(),
        check_input=False,
    )
    coef = b / scale[:, None]
    intercept = (g[-2, -1] - g[-1, :p] @ coef) / g[-1, -1]
    return np.vstack([coef, -np.ones(len(alphas)), intercept])


def train(g, valid):
    m = center(g) / g[-1, -1]
    scale = np.sqrt(np.maximum(0, m.diagonal()[:-1]))
    scale[scale < 1e-12] = 1
    maxa = np.max(np.abs(m[:-1, -1]) / scale)
    alphas = np.geomspace(maxa, maxa * 0.001, 20)
    errors = []
    for val in valid:
        b = fit(g - val, scale, alphas)
        errors.append(np.sum(b * (val @ b), axis=0) / val[-1, -1])
    choice = alphas[np.argmin(np.mean(errors, axis=0))]
    b = fit(g, scale, [choice])[:, 0]
    return b, choice, b[:-2] * scale


def cuts(n):
    q, r = divmod(n, 5)
    return np.cumsum([0] + [q + (i < r) for i in range(5)])


def crossvalidate(arrays, ages, holdouts=None):
    """Yield each held-out mouse fit, followed by the full fit when holdouts is omitted."""
    sizes = np.array([len(x) for x in arrays])
    folds = [k for k in range(len(sizes)) if sizes[k]] + [None] if holdouts is None else holdouts
    # The five inner folds are contiguous in the pooled training rows.
    # Removing a mouse shifts the cut points for all following mice.
    segments = [{0, n} for n in sizes]
    plans = {}
    for h in folds:
        valid = [[] for _ in range(5)]
        n = sizes.sum() - (sizes[h] if h is not None else 0)
        edge = cuts(n)
        pos = 0
        for j, length in enumerate(sizes):
            if j == h or not length:
                continue
            local = np.clip(edge - pos, 0, length)
            segments[j].update(local)
            for i, (l, r) in enumerate(itertools.pairwise(local)):
                if r > l:
                    valid[i].append((j, l, r))
            pos += length
        assert pos == n
        plans[h] = valid
    # Accumulate each group only once, including all possible fold boundaries.
    prefix = []
    p = next(x.shape[1] for x in arrays if len(x))
    for j, x in enumerate(arrays):
        sums = {0: np.zeros((p + 2, p + 2))}
        edges = sorted(segments[j])
        for a, b in itertools.pairwise(edges):
            sums[b] = sums[a] + moments(x[a:b], np.repeat(ages[j], b - a))
        prefix.append(sums)
    total = sum(m[n] for m, n in zip(prefix, sizes))
    for h, valid in plans.items():
        g = total if h is None else total - prefix[h][sizes[h]]
        vals = [sum(prefix[j][b] - prefix[j][a] for j, a, b in parts) for parts in valid]
        assert np.allclose(sum(vals), g, atol=1e-7)
        yield h, train(g, vals)
