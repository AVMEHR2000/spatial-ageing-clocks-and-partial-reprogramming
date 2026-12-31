"""Distance gradients, activation scores and ancillary controls from notebooks 2A and 5D."""

from common import np, save, meta, matrix, blocks
from neighbors import cKDTree, cutoffs, farthest
from proximity import acceleration, stat
from scipy.stats import mannwhitneyu

signatures = {
    "Microglia": "B2m Trem2 Ccl2 Apoe Axl Itgax Cd9 C1qa C1qc Lyz2 Ctss Il6 Il1a Il1b Cd69 Il12b AW112010 Cxcl3 Ptgs2 Irg1 Acpp",
    "Oligodendrocyte": "C4b Il33 Il18 Serpina3n Cdkn1a Tnfrsf12a H2-D1 Stat1 Ifit1",
}


def strata(d, eff, ix):
    parts = []
    r = d["subregion"]
    for j, s in blocks(d):
        sources = np.flatnonzero(d["celltype"][s] == eff) + s.start
        if len(sources) < 2:
            continue
        targets = ix[(ix >= s.start) & (ix < s.stop)]
        if not len(targets):
            continue
        tree = cKDTree(d["xy"][sources])
        distance = tree.query(d["xy"][targets])[0]
        for k in np.unique(r[targets]):
            sel = r[targets] == k
            parts.append(
                (targets[sel], distance[sel], cutoffs["aging_coronal"][d["subregion_levels"][k]])
            )
    return parts


def groups(parts, multiplier, width):
    a = []
    b = []
    for ix, distance, radius in parts:
        radius *= multiplier
        near = (distance < radius) & (distance > radius - width)
        pool = np.flatnonzero(distance >= radius)
        n = int(near.sum())
        if not n or 0 < len(pool) < n:
            continue
        a.extend(ix[near])
        b.extend(ix[pool[farthest(distance[pool], n)]])
    return np.array(a, int), np.array(b, int)


def main():
    key = "aging_coronal"
    d = meta(key)
    z = acceleration(key, d)
    types = list(d["celltype_levels"])
    ages = d["age"]
    curves = []
    for eff, tgts in [
        ("NSC", ["Oligodendrocyte", "OPC", "Pericyte"]),
        ("T cell", ["Pericyte", "VSMC", "Oligodendrocyte"]),
    ]:
        for target in tgts:
            parts = strata(
                d, types.index(eff), np.flatnonzero(d["celltype"] == types.index(target))
            )
            for width in [np.inf, 15]:
                for f in np.arange(1, 10, 0.25):
                    a, b = groups(parts, f, width)
                    t, p, e = stat(z[a], z[b], 10)
                    curves.append(
                        dict(
                            effector=eff,
                            target=target,
                            ring_width=width,
                            multiplier=f,
                            near=len(a),
                            far=len(b),
                            t=t,
                            p=p,
                            effect=e,
                        )
                    )
    save("distance_gradients", curves)
    genes = list(d["genes"])
    markers = ["Reln", "Lamp5", "Vip", "Sst", "Pvalb"]
    cortex = np.empty((len(ages), len(markers)))
    activation = {k: np.empty(len(ages)) for k in signatures}
    for j, s in blocks(d):
        for c in np.unique(d["celltype"][s]):
            ix = np.flatnonzero(d["celltype"][s] == c) + s.start
            x = np.load(matrix(key, j, c, "raw"), mmap_mode="r")
            cortex[ix] = x[:, [genes.index(m) for m in markers]]
            for ct, g in signatures.items():
                act = np.expm1(x[:, np.isin(genes, g.split())]).sum(1)
                activation[ct][ix] = act * d["total"][ix] / (250 * d["volume"][ix])
    marker_rows = []
    for r, name in enumerate(d["subregion_levels"]):
        if not name.startswith("CTX"):
            continue
        take = d["subregion"] == r
        for i, g in enumerate(markers):
            q = cortex[take, i]
            marker_rows.append(
                dict(
                    region=name,
                    marker=g,
                    cells=len(q),
                    mean_log_expression=q.mean(),
                    positive=np.mean(q > 0),
                )
            )
    save("cortex_markers", marker_rows)
    rows = []
    histograms = []
    for ct, y in activation.items():
        limit = np.quantile(y, 0.998)
        keep = np.flatnonzero((d["celltype"] == types.index(ct)) & (y > limit))
        parts = strata(d, types.index("T cell"), keep)
        a, b = groups(parts, 1, np.inf)
        u, p = mannwhitneyu(y[a], y[b])
        for effector in ("T cell", "NSC", "B cell", "Neutrophil"):
            source = types.index(effector)
            dist = np.concatenate([q for _, q, _ in strata(d, source, keep)])
            counts, bins = np.histogram(dist, bins=20, range=(0, 2500))
            for k, n in enumerate(counts):
                histograms.append(
                    dict(
                        target=ct,
                        source=effector,
                        total_sources=np.sum(d["celltype"] == source),
                        finite=len(dist),
                        left=bins[k],
                        right=bins[k + 1],
                        count=n,
                        density=n / counts.sum() / 125,
                    )
                )
        _, _, effect = stat(z[a], z[b], 10)
        rows.append(
            dict(
                target=ct,
                selected=len(keep),
                near=len(a),
                far=len(b),
                age_effect=effect,
                mean_near=y[a].mean(),
                mean_far=y[b].mean(),
                u=u,
                p=p,
            )
        )
    save("activation", rows)
    save("activation_histograms", histograms)


if __name__ == "__main__":
    main()
