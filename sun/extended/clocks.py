"""Nested mouse holdout with exact Gram sums over contiguous fivefold splits.
The scaler belongs to the outer fold as in the original LassoCV pipeline.
"""

from common import np, sys, CACHE, save, meta, matrix, blocks, model
from scipy.stats import pearsonr
from sklearn.linear_model import lasso_path, LassoCV
from sklearn.preprocessing import StandardScaler


def moments(x, y):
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
    sizes = np.array([len(x) for x in arrays])
    folds = [k for k in range(len(sizes)) if sizes[k]] + [None] if holdouts is None else holdouts
    segments = [set([0, n]) for n in sizes]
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
            for i, (l, r) in enumerate(zip(local, local[1:])):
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
        for a, b in zip(edges, edges[1:]):
            sums[b] = sums[a] + moments(x[a:b], np.repeat(ages[j], b - a))
        prefix.append(sums)
    total = sum(m[n] for m, n in zip(prefix, sizes))
    for h, valid in plans.items():
        g = total if h is None else total - prefix[h][sizes[h]]
        vals = [sum(prefix[j][b] - prefix[j][a] for j, a, b in parts) for parts in valid]
        assert np.allclose(sum(vals), g, atol=1e-7)
        yield h, train(g, vals)


def run(c, method, d, key="aging_coronal"):
    ct = d["celltype_levels"][c]
    parts = list(blocks(d))
    arrays = [
        np.load(matrix(key, j, c, method), mmap_mode="r")
        if matrix(key, j, c, method).exists()
        else np.empty((0, 0))
        for j, s in parts
    ]
    ages = np.array([d["age"][s.start] for j, s in parts])
    rows = [np.flatnonzero(d["celltype"][s] == c) + s.start for j, s in parts]
    assert all(len(a) == len(r) for a, r in zip(arrays, rows))
    pred = [np.array([]) for _ in parts]
    for h, (b, alpha, scaled) in crossvalidate(arrays, ages):
        if h is not None:
            pred[h] = arrays[h] @ b[:-2] + b[-1]
    p = np.concatenate(pred)
    ix = np.concatenate(rows)
    medians = [np.median(x) for x in pred if len(x)]
    r = pearsonr(d["age"][ix], p)
    mouse = pearsonr([a for a, x in zip(ages, pred) if len(x)], medians)
    ci = r.confidence_interval()
    cm = mouse.confidence_interval()
    w = model(ct)
    err = np.max(abs(scaled - w["coef"])) if method == "spatial" else np.nan
    record = dict(
        cell_type=ct,
        method=method,
        cells=len(ix),
        mice=len(medians),
        r=r.statistic,
        low=ci.low,
        high=ci.high,
        mouse_r=mouse.statistic,
        mouse_low=cm.low,
        mouse_high=cm.high,
        mae=np.mean(abs(p - d["age"][ix])),
        alpha=alpha,
        max_coefficient_error=err,
    )
    print(ct, method, round(record["r"], 4), round(record["mouse_r"], 4), round(err, 6), flush=True)
    np.savez(CACHE / f"cv_{method}_{c}.npz", ix=ix, pred=p, scaled=scaled, b=b, **record)
    return record


def verify():
    rng = np.random.default_rng(998)
    errors = []
    for n in [41, 720]:
        x = [rng.standard_normal((n + i, 33)) for i in range(8)]
        y = np.arange(8, dtype=float)
        for h, (b, alpha, _) in crossvalidate(x, y, [0, 3, None]):
            X = np.vstack([a for i, a in enumerate(x) if i != h])
            Y = np.concatenate([np.repeat(y[i], len(a)) for i, a in enumerate(x) if i != h])
            Z = StandardScaler().fit_transform(X)
            ref = LassoCV(alphas=20, cv=5, max_iter=10000).fit(Z, Y)
            e = np.max(abs(ref.predict(Z) - (X @ b[:-2] + b[-1])))
            assert e < 1e-6 and np.isclose(ref.alpha_, alpha), (e, alpha, ref.alpha_)
            errors.append(e)
    print("Maximum disagreement with direct LassoCV", max(errors))


if __name__ == "__main__":
    verify()
    if "test" not in sys.argv:
        d = meta("aging_coronal")
        methods = sys.argv[2:] or ["spatial", "raw"]
        for method in methods:
            records = []
            order = np.argsort(np.bincount(d["celltype"]))
            for c in order:
                path = CACHE / f"cv_{method}_{c}.npz"
                if not path.exists():
                    record = run(c, method, d)
                else:
                    with np.load(path) as a:
                        record = {k: a[k].item() for k in a.files if a[k].ndim == 0}
                records.append(record)
            save("cv_" + method, records)
