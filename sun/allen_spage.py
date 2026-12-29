"""Coronal references and the SpaGE predictor used for the Allen checks."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from tempfile import TemporaryDirectory

from run import acquire, here  # isort: skip

import h5py
import numpy as np
from check import read, table
from prepare import labels, prepare
from scipy.stats import zscore
from sensitivity import spatial_block
from sklearn.decomposition import PCA
from sklearn.preprocessing import normalize
from transfer import restrict_panel


def pseudobulk(x):
    """Match clock_preprocessing.pseudobulk. Return the final RNG state for PCA."""
    seeds = np.random.RandomState(444).randint(0, 1000000, 100)
    indices = []
    for seed in seeds:
        rng = np.random.RandomState(seed)
        indices.append(rng.choice(len(x), 20))
    return x[np.asarray(indices)].mean(axis=1), rng


def build_reference(name, panel, d, scratch, order, models, cache):
    c = list(d["types"]).index(name)
    rows = read(models, "transfer_parameters" if panel == 300 else "filtered_parameters")
    beta = {r["term"]: float(r[name]) for r in rows if r["term"] != "(intercept)"}
    keep = np.isin(d["genes"], list(beta))
    genes = d["genes"][keep]
    if len(genes) != panel or list(genes) != list(beta):
        raise ValueError("Check model terms and coronal gene order")
    banks = []
    total = np.zeros(panel)
    squares = np.zeros(panel)
    n = 0
    for j in order:
        a, b = d["edges"][j : j + 2]
        x = np.load(scratch / f"{j}_{c}.npy", mmap_mode="r")
        if panel != 300:
            x = restrict_panel(np.expm1(x), keep)
        xy = d["xy"][a:b][d["ct"][a:b] == c]
        block = spatial_block(x, xy, 20)
        banks.append(pseudobulk(block)[0])
        n += len(block)
        total += block.sum(0)
        squares += np.einsum("ij,ij->j", block, block)
    # Allen inputs are already scaled. Recover the standardized slopes from the
    # per-unit parameters on the original coronal population, never on Allen.
    scale = np.sqrt(np.maximum(0, squares / n - (total / n) ** 2))
    scale[scale < 1e-12] = 1
    slopes = np.array(list(beta.values())) * scale
    if panel == 300:
        expected = np.array([float(r[name]) for r in read(models, "coefficients")])
        np.testing.assert_allclose(slopes, expected, rtol=0, atol=1e-9)
        slopes = expected
    np.savez(
        cache / f"{panel}_{name}.npz",
        source=np.vstack(banks),
        genes=genes.astype(str),
        last_size=len(block),
        beta=slopes,
    )
    print("Reference", name, panel, n, flush=True)


def references(root, models, cache, workers):
    cache.mkdir(parents=True, exist_ok=True)
    names = sorted(
        {r[3] for r in table(root, 12, 1)[1:] if r[1] and r[1].startswith("MERFISH (Allen")}
    )
    with TemporaryDirectory(dir=root, prefix="reference-") as tmp:
        scratch = Path(tmp)
        path = root / "aging_coronal.h5ad"
        d = prepare(path, scratch)
        with h5py.File(path) as f:
            categories = labels(f, "mouse_id")[0]
        # The original groupby traverses categorical IDs in their category order.
        ids = [m["mouse"] for m in d["mice"]]
        order = [ids.index(k) for k in categories]
        counts = dict(zip(d["types"], np.bincount(d["ct"])))
        jobs = sorted(
            [(ct, p) for ct in names for p in (300, 220)], key=lambda job: -counts[job[0]]
        )
        with ThreadPoolExecutor(workers) as pool:
            list(
                pool.map(lambda job: build_reference(*job, d, scratch, order, models, cache), jobs)
            )


def basis(ref, query, rng, full=False):
    """Project both matrices onto retained source principal vectors."""
    a, b = [np.nan_to_num(zscore(z, axis=0)) for z in (ref, query)]

    # Use the pre-covariance-eigh PCA policy explicitly. Source and target
    # share the RNG state left by the last pseudobulk sample.
    def components(x):
        if min(x.shape) < 15:
            raise ValueError("Insufficient shared genes or samples for SpaGE")
        solver = "full" if full or max(x.shape) <= 500 or 15 >= 0.8 * min(x.shape) else "randomized"
        return PCA(15, svd_solver=solver, random_state=rng).fit(x).components_

    u, v = components(a), components(b)
    left, sv, _ = np.linalg.svd(u @ v.T)
    projection = u.T @ left[:, sv > 0.3]
    if projection.shape[1] == 0:
        raise ValueError("No retained principal vectors")
    return normalize(a @ projection), normalize(b @ projection)


def project(source, target, missing_score, block_size=1024):
    """Apply the 50-neighbour SpaGE weights to a linear combination of genes."""
    output = np.empty(len(target))
    for start in range(0, len(target), block_size):
        sim = target[start : start + block_size] @ source.T
        idx = np.argpartition(sim, -50, axis=1)[:, -50:]
        chosen = np.take_along_axis(sim, idx, axis=1)
        valid = chosen > 0
        dist = np.maximum(0, 1 - chosen) * valid
        total = dist.sum(axis=1, keepdims=True)
        n = valid.sum(axis=1, keepdims=True)
        if np.any(total <= 0) or np.any(n <= 1):
            raise ValueError("Degenerate cosine neighbours")
        weights = valid * (1 - dist / total) / (n - 1)
        output[start : start + len(sim)] = np.sum(weights * missing_score[idx], axis=1)
    return output


def spage(x, bank, shared, full=False):
    ref = bank["source"]
    missing = np.setdiff1d(np.arange(ref.shape[1]), shared)
    if np.min(ref) < 0:
        raise ValueError("The projection shortcut requires nonnegative source expression")
    last_seed = np.random.RandomState(444).randint(0, 1000000, 100)[-1]
    rng = np.random.RandomState(last_seed)
    rng.choice(int(bank["last_size"]), 20)
    source, target = basis(ref[:, shared], x, rng, full)
    # Original code clips all completed expression to zero from below. Imputed
    # genes are nonnegative here, so their linear scores can be projected directly.
    missing_score = ref[:, missing] @ bank["beta"][missing]
    measured = np.maximum(x, 0) @ bank["beta"][shared]
    return measured + project(source, target, missing_score), source.shape[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("cache", type=Path)
    parser.add_argument("--models", type=Path, default=here / "results")
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--download", action="store_true")
    args = parser.parse_args()
    acquire(args.folder, args.download)
    references(args.folder, args.models, args.cache, args.workers)


if __name__ == "__main__":
    main()
