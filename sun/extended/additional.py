"""Ancillary quantitative checks for Extended Data Figures 1, 5, 6, 9."""

from common import np, ROOT, CACHE, save, meta, level, blocks, matrix, model, zipfile, digest
from neighbors import graph_path, targets
from prepare import smooth_score
from proximity import acceleration, analyze
from scipy.stats import pearsonr, levene


def reproducibility():
    path = ROOT / "svz.zip"
    assert digest(path) == "27193a9386098eb21150f94a17510560"
    means = []
    genes = None
    with zipfile.ZipFile(path) as z:
        for name in sorted(n for n in z.namelist() if n.endswith("cell_by_gene.csv")):
            with z.open(name) as f:
                g = f.readline().decode().strip().split(",")[1:141]
                if means:
                    assert g == genes
                genes = g
                a = np.loadtxt(f, delimiter=",", usecols=range(1, 141), dtype=float)
                means.append(a.mean(0))
    r = pearsonr(*means).statistic
    print("SVZ raw correlation", r, flush=True)
    save(
        "tissue_two_sections",
        [dict(gene=g, first=x, second=y, pearson_across_genes=r) for g, x, y in zip(genes, *means)],
    )


def extra(d):
    z = acceleration("aging_coronal", d)
    by = []
    for i, reg in enumerate(d["region_levels"]):
        for r in analyze("aging_coronal", d, z, "main", d["region"] == i):
            by.append(dict(region=reg, **r))
    save("regional_proximity", by)
    labs = np.load(graph_path("aging_coronal", "main"))
    results = []
    for i, eff in enumerate(d["celltype_levels"]):
        ix = np.flatnonzero(labs[i])
        for j, tgt in enumerate(d["celltype_levels"]):
            if tgt not in targets:
                continue
            sub = ix[d["celltype"][ix] == j]
            a, b = [z[sub[labs[i, sub] == k]] for k in (1, -1)]
            if min(len(a), len(b)) < 2:
                continue
            stat, p = levene(a, b, center="median")
            results.append(dict(effector=eff, target=tgt, near=len(a), far=len(b), F=stat, p=p))
    save("equal_variance", results)


def crossbatch(d):
    rows = []
    for c, ct in enumerate(d["celltype_levels"]):
        for batch in d["batch_levels"]:
            b = np.load(CACHE / f"test_batch_{batch}_{c}.npz")["b"]
            preds = []
            ages = []
            for j, s in blocks(d):
                if level(d, "batch", s.start) == batch:
                    continue
                if not matrix("aging_coronal", j, c, "spatial").exists():
                    continue
                x = np.load(matrix("aging_coronal", j, c, "spatial"), mmap_mode="r")
                preds.extend(x @ b[:-2] + b[-1])
                ages.extend(np.repeat(d["age"][s.start], len(x)))
            rows.append(
                dict(
                    training_batch=batch,
                    cell_type=ct,
                    cells=len(ages),
                    r=pearsonr(ages, preds).statistic,
                    mae=np.mean(abs(np.subtract(preds, ages))),
                )
            )
    save("batch_transfer", rows)


def sagittal():
    from common import h5py

    d = meta("aging_sagittal")
    rows = []
    values = np.full(len(d["age"]), np.nan)
    with h5py.File(ROOT / "aging_sagittal.h5ad") as f:
        for j, s in blocks(d):
            x = f["X"][s]
            x = np.log1p(250 * x / x.sum(axis=1, keepdims=True))
            for r in ("CB", "OB"):
                for ct in targets:
                    c = list(d["celltype_levels"]).index(ct)
                    ix = np.flatnonzero(
                        (d["celltype"][s] == c)
                        & (d["subregion"][s] == list(d["subregion_levels"]).index(r))
                    )
                    if not len(ix):
                        continue
                    w = model(ct)
                    assert np.array_equal(w["genes"], d["genes"])
                    values[ix + s.start] = smooth_score(x[ix], d["xy"][s][ix], w)[0]
    for r in ("CB", "OB"):
        for ct in targets:
            c = list(d["celltype_levels"]).index(ct)
            ix = np.flatnonzero(
                (d["celltype"] == c) & (d["subregion"] == list(d["subregion_levels"]).index(r))
            )
            if len(ix) <= 100:
                continue
            groups = [values[ix][(d["age"][ix] > 10) == old] for old in (True, False)]
            med = [np.median(g) if len(g) else np.nan for g in groups]
            rows.append(
                dict(
                    region=r,
                    cell_type=ct,
                    cells=len(ix),
                    old=med[0],
                    young=med[1],
                    difference=med[0] - med[1],
                )
            )
    save("sagittal_regions", rows)


if __name__ == "__main__":
    d = meta("aging_coronal")
    extra(d)
    crossbatch(d)
    reproducibility()
    sagittal()
