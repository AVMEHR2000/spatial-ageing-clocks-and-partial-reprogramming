"""Original within-subregion, batch-specific, filtered, and neighbourhood-size fits."""

from common import np, sys, CACHE, save, meta, matrix, blocks, level, table, model
from clocks import crossvalidate
from prepare import smooth
from scipy.stats import pearsonr
from concurrent.futures import ThreadPoolExecutor


def analyze(task):
    key = "aging_coronal"
    c, variant, partition = task
    ct = d["celltype_levels"][c]
    dest = CACHE / f"test_{variant}_{partition}_{c}.npz"
    if dest.exists():
        with np.load(dest) as f:
            pred = f["pred"]
            ix = f["ix"]
            if np.isfinite(pred).all():
                y = d["age"][ix]
                group = d["subregion_levels"][partition] if variant == "region" else partition
                return dict(
                    cell_type=ct,
                    analysis=variant,
                    group=group,
                    mice=len(np.unique(y)),
                    cells=len(ix),
                    r=pearsonr(y, pred).statistic,
                    mae=np.mean(abs(y - pred)),
                )
    data = []
    ages = []
    rows = []
    for j, s in blocks(d):
        if variant == "batch" and level(d, "batch", s.start) != partition:
            continue
        ix = np.flatnonzero(d["celltype"][s] == c) + s.start
        if not len(ix):
            continue
        if variant == "region":
            inside = d["subregion"][ix] == partition
            if not np.any(inside):
                continue
        X = np.load(matrix(key, j, c, "spatial" if variant == "batch" else "raw"), mmap_mode="r")
        if variant == "region":
            ix = ix[inside]
            X = X[inside]
        if variant == "filtered":
            X = np.expm1(X[:, keep])
            total = X.sum(axis=1, keepdims=True)
            X = np.log1p(250 * X / np.where(total > 0, total, 1))
        if variant != "batch":
            X, _ = smooth(
                X,
                d["xy"][ix],
                5 if variant == "region" else (20 if variant == "filtered" else int(partition)),
            )
        data.append(X)
        ages.append(d["age"][s.start])
        rows.append(ix)
    if sum(map(len, data)) <= 100 or len(ages) < 3:
        return None
    held = []
    for h, (b, alpha, scaled) in crossvalidate(data, ages):
        if h is not None:
            held.append(data[h] @ b[:-2] + b[-1])
    ix = np.concatenate(rows)
    pred = np.concatenate(held)
    assert np.isfinite(pred).all()
    np.savez(dest, pred=pred, ix=ix, b=b, scaled=scaled)
    group = d["subregion_levels"][partition] if variant == "region" else partition
    y = d["age"][ix]
    print(ct, variant, group, len(ix), flush=True)
    return dict(
        cell_type=ct,
        analysis=variant,
        group=group,
        mice=len(ages),
        cells=len(ix),
        r=pearsonr(y, pred).statistic,
        mae=np.mean(abs(y - pred)),
    )


def transfer():
    types = d["celltype_levels"]
    W = [model(ct) for ct in types]
    slopes = np.column_stack([w["coef"] / w["scale"] for w in W])
    intercept = np.array([w["intercept"] - (w["coef"] / w["scale"]) @ w["mean"] for w in W])
    assert all(np.array_equal(w["genes"], d["genes"]) for w in W)
    results = []
    for c, ct in enumerate(types):
        pred = np.vstack(
            [
                np.load(matrix("aging_coronal", j, c, "spatial")) @ slopes + intercept
                for j, s in blocks(d)
                if matrix("aging_coronal", j, c, "spatial").exists()
            ]
        )
        age = d["age"][d["celltype"] == c]
        for j, t in enumerate(types):
            results.append(
                dict(
                    clock=t,
                    applied=ct,
                    r=pearsonr(age, pred[:, j]).statistic,
                    mae=np.mean(abs(age - pred[:, j])),
                )
            )
    save("cross_type", results)


if __name__ == "__main__":
    d = meta("aging_coronal")
    keep = np.isin(d["genes"], [a[0] for a in table(7)[1:]])
    assert keep.sum() == 220
    for v in sys.argv[2:] or ["transfer", "batch", "filtered", "region"]:
        if v == "transfer":
            transfer()
            continue
        parts = {
            "batch": d["batch_levels"],
            "filtered": [220],
            "region": range(len(d["subregion_levels"])),
        }.get(v, [int(v[1:])] if v.startswith("k") else [])
        tasks = [(c, v, p) for c in np.argsort(np.bincount(d["celltype"])) for p in parts]
        with ThreadPoolExecutor(3) as pool:
            result = [r for r in pool.map(analyze, tasks) if r]
        save("cv_" + v, result)
