"""Reconstruct age trends, sample composition, and gene trajectory classes."""

from common import np, sys, save, meta, matrix, blocks, level, table, files
from scipy.stats import pearsonr, spearmanr, norm
from sklearn.cluster import KMeans
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import adjusted_rand_score


class LegacySeed(np.random.RandomState):
    """Match the first unweighted k-means++ draw used by scikit-learn 1.2.2."""

    def choice(self, a, *args, **kwargs):
        prob = kwargs.get("p")
        if prob is not None and np.ptp(prob) == 0 and not args and "size" not in kwargs:
            return self.randint(a)
        return super().choice(a, *args, **kwargs)


def limits(r, n):
    return np.tanh(
        np.arctanh(np.clip(r, -1 + 1e-15, 1 - 1e-15))
        + np.array([-1, 1]) * norm.ppf(0.975) / np.sqrt(n - 3)
    )


def composition(key, d):
    head, *refs = table(6, 1 if key == "aging_coronal" else 2)
    result = []
    ages = np.unique(d["age"])
    for j in range(1, len(head), 4):
        reg = head[j].split(" (")[0]
        take = (
            np.ones(len(d["age"]), bool)
            if reg == "all regions"
            else d["region"] == list(d["region_levels"]).index(reg)
        )
        denominator = np.array(
            [
                np.bincount(
                    d["celltype"][take & (d["age"] == a)], minlength=len(d["celltype_levels"])
                )
                for a in ages
            ]
        )
        props = denominator / denominator.sum(1, keepdims=True)
        for ref in refs:
            if not ref[0]:
                continue
            y = props[:, list(d["celltype_levels"]).index(ref[0])]
            if np.ptp(y) > 0:
                r, p = pearsonr(ages, y)
                l, h = limits(r, len(ages))
            else:
                r = p = l = h = np.nan
            checks = np.array(
                [a - b for a, b in zip([r, p, l, h], ref[j : j + 4]) if isinstance(b, (float, int))]
            )
            result.append(
                dict(
                    cell_type=ref[0],
                    region=reg,
                    ages=len(ages),
                    r=r,
                    p=p,
                    low=l,
                    high=h,
                    paper_r=ref[j],
                    compared=len(checks),
                    max_abs_error=max(abs(checks), default=np.nan),
                )
            )
    save(key + "_composition", result)
    print(
        key, "composition", len(result), np.nanmax([x["max_abs_error"] for x in result]), flush=True
    )


def samples(key, d):
    refs = {str(x[0]): x for x in table(4)[1:]}
    qc = {str(x[1]): x for x in table(3, 1)[1:] if x[0] == key}
    panel = set(x[1] for x in table(1)[1:])
    types = set(x[0] for x in table(5, key)[1:])
    out = []
    prop = []
    for j, s in blocks(d):
        mouse = str(level(d, "mouse_id", s.start))
        age = d["age"][s.start]
        assert np.ptp(d["age"][s]) == 0
        slide = level(d, "slide_id", s.start)
        group = level(d, "cohort", s.start)
        n = s.stop - s.start
        r = refs.get(mouse, [""] * 6)
        q = qc.get(mouse, [""] * 10)
        out.append(
            dict(
                dataset=key,
                mouse=mouse,
                age=age,
                slide=slide,
                cohort=group,
                cells=n,
                table3_final=q[-1],
                table4_cells=r[-1],
                age_match=age == r[1],
                slide_match=str(slide) == str(r[2]),
                cohort_match=str(group) == str(r[3]),
                genes_in_table1=len(panel.intersection(d["genes"])),
                types_in_table5=len(types.intersection(d["celltype_levels"])),
                types_observed=len(d["celltype_levels"]),
            )
        )
        for c, ct in enumerate(d["celltype_levels"]):
            count = np.sum(d["celltype"][s] == c)
            prop.append(
                dict(
                    mouse=mouse,
                    age=age,
                    cohort=group,
                    cell_type=ct,
                    cells=count,
                    fraction=count / n,
                )
            )
    save(key + "_metadata", out)
    save(key + "_fractions", prop)


def trends(d):
    head, *refs = table(7)
    genes = list(d["genes"])
    ages = np.unique(d["age"])
    order = np.argsort([d["age"][s.start] for j, s in blocks(d)])
    assert len(ages) == len(order)
    out = []
    counts = []
    columns = []
    names = []
    for c in np.argsort(d["celltype_levels"]):
        ct = d["celltype_levels"][c]
        j = head.index(ct + "_PValue")
        avg = []
        times = []
        series = np.full((len(d["subregion_levels"]), len(genes), len(ages)), np.nan)
        for i, s in blocks(d):
            ix = np.flatnonzero(d["celltype"][s] == c)
            if not len(ix):
                continue
            raw = np.load(matrix("aging_coronal", i, c, "raw"))
            avg.append(raw.mean(0))
            times.append(d["age"][s.start])
            # 2D uses linear library-normalized counts. Constant factors cancel in z-scores.
            linear = np.expm1(raw)
            for k in np.unique(d["subregion"][s][ix]):
                series[k, :, i] = np.mean(linear[d["subregion"][s][ix] == k], axis=0)
        for k in np.argsort(d["subregion_levels"]):
            a = series[k][:, order].copy()
            if np.isfinite(a[0]).sum() < 0.7 * len(ages):
                continue
            for i in range(len(ages)):
                miss = np.isnan(a[:, i])
                a[miss, i] = a[miss, i - 1] if i else 0
            columns.extend(a)
            names.extend([(g, ct + "_" + d["subregion_levels"][k]) for g in genes])
        pos = neg = 0
        for row in refs:
            gene = row[0]
            r, p = spearmanr(times, np.array(avg)[:, genes.index(gene)])
            lo, hi = limits(r, len(times))
            pos += int(r > 0.3 and lo > 0)
            neg += int(r < -0.3 and hi < 0)
            err = [
                abs(x - y)
                for x, y in zip([p, r, lo, hi], row[j : j + 4])
                if isinstance(y, (float, int))
            ]
            out.append(
                dict(
                    cell_type=ct,
                    gene=gene,
                    rho=r,
                    p=p,
                    low=lo,
                    high=hi,
                    reference_rho=row[j + 1],
                    max_error=max(err, default=np.nan),
                )
            )
        counts.append(dict(cell_type=ct, increasing=pos, decreasing=neg))
    save("gene_age", out)
    save("gene_counts", counts)
    print("gene trends", len(out), np.nanmax([x["max_error"] for x in out]))
    # Include the single age vector used by the released notebook.
    z = StandardScaler().fit_transform(np.array(columns + [ages]).T).T
    mapping = {
        6: "Increasing Late",
        0: "Increasing Gradual",
        3: "Midlife Trough",
        4: "Early Peak",
        8: "Midlife Peak",
        5: "Late Peak",
        2: "Midlife Decrease",
        7: "Decreasing Early",
        1: "Decreasing Gradual",
    }
    known = {(r[0], h): r[j] for r in refs for j, h in enumerate(head) if j >= 73}
    summary = []
    from profiles import profiles, membership

    for k in [3, 9, 15]:
        labels = KMeans(n_clusters=k, random_state=LegacySeed(444), n_init=1).fit_predict(z)
        profiles(z, labels, mapping, ages)
        summary.extend(
            dict(
                k=k,
                cluster=c,
                count=sum(labels == c),
                **{str(age): v for age, v in zip(ages, np.median(z[labels == c], axis=0))},
            )
            for c in range(k)
        )
        if k == 9:
            rows = [
                dict(gene=g, stratum=s, cluster=lab, assigned=mapping[lab], published=known[(g, s)])
                for (g, s), lab in zip(names, labels)
                if (g, s) in known
            ]
            print(
                "trajectories assigned",
                len(rows),
                "of",
                len(known),
                "labels agree",
                sum(r["assigned"] == r["published"] for r in rows),
                "ARI",
                adjusted_rand_score([r["published"] for r in rows], [r["cluster"] for r in rows]),
            )
            save("trajectories", rows)
            changes = []
            for tolerance in (1e-4, 0.0):
                check = KMeans(
                    n_clusters=9, random_state=LegacySeed(444), n_init=1, tol=tolerance
                ).fit(z)
                recovered = [
                    mapping[lab] == known[(g, st)]
                    for (g, st), lab in zip(names, check.labels_)
                    if (g, st) in known
                ]
                changes.append(
                    dict(
                        tolerance=tolerance,
                        iterations=check.n_iter_,
                        labels=len(recovered),
                        agreements=sum(recovered),
                    )
                )
            save("trajectory_sensitivity", changes)
            membership(rows, mapping, d)
    save("cluster_profiles", summary)


if __name__ == "__main__":
    for key in sys.argv[2:] or files:
        d = meta(key)
        samples(key, d)
        if key.startswith("aging"):
            composition(key, d)
        if key == "aging_coronal":
            trends(d)
