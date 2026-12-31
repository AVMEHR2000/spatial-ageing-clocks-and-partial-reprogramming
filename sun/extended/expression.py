"""Measured-gene components of Figure 5 and Supplementary Figures 7 and 8."""

from common import np, save, meta, matrix, blocks
from neighbors import targets, cutoffs, graph_path, cKDTree
from proximity import acceleration
from scipy.stats import mannwhitneyu


def main():
    key = "aging_coronal"
    d = meta(key)
    types = list(d["celltype_levels"])
    genes = list(d["genes"])
    labels = np.load(graph_path(key, "main"), mmap_mode="r")
    ring = np.load(graph_path(key, "ring"), mmap_mode="r")
    effs = [types.index(ct) for ct in ("T cell", "NSC", "Neuroblast")]
    keep = np.isin(d["celltype"], effs) | np.any(labels[effs] != 0, axis=0)
    z = acceleration(key, d)
    nsc = types.index("NSC")
    markers = ["Bst2", "Stat1", "Cd9", "Vegfa"]
    measured = np.zeros((len(z), 4))
    avg = np.full(len(z), np.nan)
    for j, s in blocks(d):
        ix = np.flatnonzero(keep[s]) + s.start
        tree = cKDTree(d["xy"][ix])
        cell_ids = ix[d["celltype"][ix] == nsc]
        neigh = tree.query_ball_point(d["xy"][cell_ids], max(cutoffs[key].values()))
        for i, adj in zip(cell_ids, neigh):
            nbr = ix[adj]
            avg[i] = np.mean(z[nbr[nbr != i]]) if len(nbr) > 1 else 0.0
        for c in np.unique(d["celltype"][ix]):
            yy = np.flatnonzero(d["celltype"][s] == c) + s.start
            x = np.load(matrix(key, j, c, "raw"), mmap_mode="r")
            measured[yy] = x[:, [genes.index(m) for m in markers]]
    threshold = np.nanmedian(avg)
    results = []
    for i, m in enumerate(markers):
        a, b = (
            [measured[labels[effs[0]] == k, i] for k in (1, -1)]
            if i < 2
            else [measured[avg < threshold, i], measured[avg >= threshold, i]]
        )
        u, p = mannwhitneyu(a, b)
        results.append(
            dict(
                panel="5c" if i < 2 else "5g",
                gene=m,
                comparison="near vs far T cells" if i < 2 else "strong vs weak NSCs",
                n1=len(a),
                n2=len(b),
                mean1=np.mean(a),
                mean2=np.mean(b),
                u=u,
                p=p,
            )
        )
    save("figure5_genes", results)
    rows = []
    for eff in effs[:2]:
        for ct in targets:
            c = types.index(ct)
            for tag, lab in [("main", labels[eff]), ("ring", ring[eff])]:
                selected = []
                for j, s in blocks(d):
                    ix = np.flatnonzero(d["celltype"][s] == c) + s.start
                    if not len(ix):
                        continue
                    y = lab[ix]
                    x = np.load(matrix(key, j, c, "raw"), mmap_mode="r")
                    selected.append((x[y == 1], x[y == -1]))
                a, b = [np.vstack(arrays) for arrays in zip(*selected)]
                if not min(len(a), len(b)):
                    continue
                u, p = mannwhitneyu(a, b, axis=0)
                with np.errstate(divide="ignore", invalid="ignore"):
                    lfc = np.log2(np.expm1(a).mean(0) / np.expm1(b).mean(0))
                rows.extend(
                    dict(
                        matching=tag,
                        effector=types[eff],
                        target=ct,
                        gene=g,
                        near=len(a),
                        far=len(b),
                        u=u[i],
                        p=p[i],
                        log2fc=lfc[i],
                    )
                    for i, g in enumerate(genes)
                )
    save("spillover", rows)
    print("gene tests", len(rows))


if __name__ == "__main__":
    main()
