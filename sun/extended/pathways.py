"""Audit Fisher tests conditional on published term annotations, plus gene list reconstruction."""

import csv, io, zipfile
from common import np, h5py, openpyxl, ROOT, OUT, meta, save, model, datafile, blocks
from scipy.stats import hypergeom, mannwhitneyu


def endothelial():
    d = meta("exercise")
    data = []
    groups = []
    ventricle = []
    with h5py.File(datafile("exercise")) as f:
        for j, s in blocks(d):
            arm = d["cohort_levels"][d["cohort"][s.start]]
            if arm not in ("old_exercise", "old_control"):
                continue
            u = d["celltype"][s] == list(d["celltype_levels"]).index("Endothelial")
            raw = f["X"][s][u]
            data.append(np.log1p(raw / (raw.sum(1, keepdims=True) / 250.0)))
            groups.extend([arm == "old_exercise"] * len(raw))
            ventricle.extend(d["region_levels"][d["region"][s][u]] == "VEN")
    x = np.vstack(data)
    groups = np.array(groups)
    ventricle = np.array(ventricle)
    stats = []
    sets = {}
    for subset, loc in [(~ventricle, "No VEN"), (ventricle, "VEN")]:
        a, b = x[subset & groups], x[subset & ~groups]
        test = mannwhitneyu(a, b, axis=0, alternative="two-sided")
        # Notebook 2C takes means after reversing log1p. The rank test uses
        # log-normalized values. A linear mean ratio determines direction.
        means = a.mean(0) - b.mean(0)
        exercise_mean = np.expm1(a).mean(axis=0, dtype=np.float64)
        control_mean = np.expm1(b).mean(axis=0, dtype=np.float64)
        change = exercise_mean - control_mean
        ratio = np.full(exercise_mean.shape, np.nan)
        np.divide(exercise_mean, control_mean, out=ratio, where=control_mean > 0)
        ratio[(exercise_mean > 0) & (control_mean == 0)] = np.inf
        for i, g in enumerate(d["genes"]):
            stats.append(
                dict(
                    region=loc,
                    gene=g,
                    exercise_cells=len(a),
                    control_cells=len(b),
                    mean_log_difference=means[i],
                    exercise_linear_mean=exercise_mean[i],
                    control_linear_mean=control_mean[i],
                    exercise_control_ratio=ratio[i],
                    linear_difference=change[i],
                    u=test.statistic[i],
                    p=test.pvalue[i],
                )
            )
        for side, sign in [("Increasing", 1), ("Decreasing", -1)]:
            sets[f"Endothelial ({side}) {loc}"] = set(
                d["genes"][(sign * change > 0) & (test.pvalue < 0.05)]
            )
    save("endothelial_exercise", stats)
    return sets


def read(name):
    with (OUT / f"{name}.csv").open() as f:
        return list(csv.DictReader(f))


def selected(i, name):
    if i == 13:
        return exercise[name]
    if i == 9:
        return {
            r["gene"]
            for r in trajectories
            if r["stratum"] == "Oligodendrocyte_CC/ACO" and r["assigned"] == name
        }
    ct, direction = name.rsplit("_", 1)
    ct = ct.replace("Neuron.", "Neuron-").replace(".cell", " cell")
    up = direction == "increasing"
    if i == 8:
        return {
            r["gene"]
            for r in trends
            if r["cell_type"] == ct
            and (
                (float(r["rho"]) > 0.3 and float(r["low"]) > 0)
                if up
                else (float(r["rho"]) < -0.3 and float(r["high"]) < 0)
            )
        }
    w = model(ct)
    coefs = (1 if up else -1) * w["coef"]
    return set(w["genes"][np.argsort(-coefs)[: min(50, int((coefs > 0).sum()))]])


def infer(sheets):
    # Expected = annotated * selected / background. It is printed to two decimals.
    # Solve all rounding constraints without using Fisher probabilities.
    candidates = np.arange(1, 301)
    ranges = []
    for rows in sheets:
        a, _, e = np.asarray([r[2:5] for r in rows], dtype=float).T
        lo = max((e - 0.005000001) / a)
        hi = min((e + 0.005000001) / a)
        candidates = candidates[
            (candidates >= max(a)) & (np.ceil(candidates * lo) <= np.floor(candidates * hi))
        ]
        ranges.append((lo, hi))
    assert len(candidates) == 1
    N = int(candidates[0])
    sizes = []
    for lo, hi in ranges:
        assert np.ceil(N * lo) == np.floor(N * hi)
        sizes.append(int(np.ceil(N * lo)))
    return N, sizes


def run(i):
    with zipfile.ZipFile(ROOT / "supp.zip") as z:
        path = next(a for a in z.namelist() if f"TableS{i}_" in a)
        w = openpyxl.load_workbook(io.BytesIO(z.read(path)), data_only=True, read_only=True)
        tables = [list(sheet.values)[1:] for sheet in w.worksheets]
    N, sizes = infer(tables)
    stats = []
    summary = []
    for name, rows, n in zip(w.sheetnames, tables, sizes):
        genes = selected(i, name)
        published = set()
        probs = hypergeom.sf(np.array([r[3] for r in rows]) - 1, N, n, [r[2] for r in rows])
        equal = 0
        for row, p in zip(rows, probs):
            go, term, A, k, E, F, overlap = row
            overlap = set(overlap.split())
            published.update(overlap)
            match = abs(p - float(F)) <= 0.5 * 10 ** (-len(F.split(".")[1])) + 1.0e-12
            equal += int(match)
            stats.append(
                dict(
                    sheet=name,
                    term_id=go,
                    term=term,
                    background=N,
                    selected=n,
                    annotated=A,
                    significant=k,
                    expected=E,
                    p=p,
                    published_p=F,
                    p_matches=match,
                    listed_genes=len(overlap),
                    listed_in_reconstructed_set=len(overlap & genes),
                )
            )
        summary.append(
            dict(
                table=i,
                sheet=name,
                terms=len(rows),
                matching_p=equal,
                background=N,
                inferred_selected=n,
                reconstructed_genes=len(genes),
                unique_listed=len(published),
                listed_in_reconstructed_set=len(genes & published),
                missing_listed_genes=" ".join(sorted(published - genes)),
            )
        )
    save(f"go_table{i}", stats)
    print(
        i,
        N,
        len(stats),
        sum(a["matching_p"] for a in summary),
        sum(a["listed_in_reconstructed_set"] for a in summary),
        sum(a["unique_listed"] for a in summary),
        flush=True,
    )
    return summary


if __name__ == "__main__":
    trends = read("gene_age")
    trajectories = read("trajectories")
    exercise = endothelial()
    save("go_checks", [a for i in [8, 9, 11, 13] for a in run(i)])
