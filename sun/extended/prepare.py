"""Read one mouse at a time and reconstruct the SpatialSmooth expression matrix."""

from common import (
    np,
    sys,
    h5py,
    CACHE,
    digest,
    datafile,
    files,
    field,
    blocks,
    matrix,
    level,
    model,
    save,
)
from scipy.spatial import cKDTree
from scipy.sparse import csr_matrix
from concurrent.futures import ThreadPoolExecutor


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


def score(x, w):
    return ((x - w["mean"]) / w["scale"]) @ w["coef"] + w["intercept"]


def smooth_score(x, xy, w):
    if len(x) < 500:
        z, t = smooth(x, xy)
        return score(z, w), t
    A = transition(xy, 20)
    # A gene still changing at each step proves the complete matrix cannot stop.
    # A fixed number of row-stochastic updates commutes with the affine clock.
    # If the diagnostic subset stops early we evaluate the full matrix.
    n = (x > 0).sum(axis=0)
    witness = np.argsort(np.where(n > 0, n, len(x) + 1))[:12]
    _, t = propagate(x[:, witness], A)
    if t < 30:
        z, t = propagate(x, A)
        return score(z, w), t
    base = score(x, w)
    y = base
    for i in range(30):
        y = 0.8 * (A @ y) + (1 - 0.8) * base
    return y, 30


def prepare(key):
    p = datafile(key)
    assert digest(p) == files[key], p
    print(key, "MD5 verified", flush=True)
    with h5py.File(p) as f, ThreadPoolExecutor(3) as pool:
        d = {
            "genes": np.array(f["var/_index"].asstr()[:], str),
            "xy": f["obsm/spatial"][:],
            "age": f["obs/age"][:],
        }
        for k in ("mouse_id", "slide_id", "cohort", "celltype", "region", "subregion", "batch"):
            if k in f["obs"]:
                d[k + "_levels"], d[k] = field(f, k)
        n = len(d["age"])
        d["pred"] = np.full(n, np.nan)
        d["total"] = np.empty(n)
        d["volume"] = f["obs/volume"][:]
        types = d["celltype_levels"]
        weights = {
            ct: model(ct) for ct in types if (CACHE.parent / "models" / (ct + ".npz")).exists()
        }
        order = {ct: [list(d["genes"]).index(g) for g in w["genes"]] for ct, w in weights.items()}
        records = []
        for j, s in blocks(d):
            mouse = level(d, "mouse_id", s.start)
            raw = f["X"][s]
            d["total"][s] = raw.sum(1)
            assert np.all(d["total"][s] > 0) and np.all(d["volume"][s] > 0)
            x = raw / d["volume"][s, None]
            x = np.log1p(x / (x.sum(1, keepdims=True) / 250.0))

            def analyze(c):
                ct = types[c]
                ix = np.flatnonzero(d["celltype"][s] == c)
                xx = x[ix]
                if key == "aging_coronal":
                    np.save(matrix(key, j, c, "raw"), xx)
                if key != "aging_coronal" and ct in weights:
                    ages, t = smooth_score(xx[:, order[ct]], d["xy"][s][ix], weights[ct])
                    d["pred"][s][ix] = ages
                    return dict(
                        mouse=mouse,
                        cell_type=ct,
                        cells=len(ix),
                        iterations=t,
                        median_full_model=np.median(ages),
                    )
                z, t = smooth(xx, d["xy"][s][ix])
                if key == "aging_coronal":
                    np.save(matrix(key, j, c, "spatial"), z)
                val = np.nan
                if ct in weights:
                    w = weights[ct]
                    score = ((z[:, order[ct]] - w["mean"]) / w["scale"]) @ w["coef"] + w[
                        "intercept"
                    ]
                    d["pred"][s][ix] = score
                    val = np.median(score)
                return dict(
                    mouse=mouse, cell_type=ct, cells=len(ix), iterations=t, median_full_model=val
                )

            records.extend(pool.map(analyze, np.unique(d["celltype"][s])))
            print(key, j, mouse, s.stop, flush=True)
        np.savez(CACHE / (key + ".npz"), **d)
        save(key + "_scores", records)


if __name__ == "__main__":
    for key in sys.argv[2:] or files:
        prepare(key)
