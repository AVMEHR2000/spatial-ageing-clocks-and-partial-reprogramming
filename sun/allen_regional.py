"""Recalculate the Allen age-by-condition, region and expression panels."""

import argparse
import json
from pathlib import Path
import h5py
import numpy as np
from scipy.stats import mannwhitneyu
from allen import column
from allen_proximity import TYPES, assign, groups, center, load_scores
from check import write
from run import here

REGIONS = {
    "corpus callosum": "CC/ACO",
    "olfactory region": "CC/ACO",
    "cortical layer II/III": "CTX",
    "cortical layer V": "CTX",
    "cortical layer VI": "CTX",
    "pia mater": "CTX",
    "striatum": "STR",
    "brain ventricle": "VEN",
}
GENES = ["C4b", "Il33", "Il18", "Serpina3n", "Cdkn1a", "Tnfrsf12a", "H2-D1", "Stat1", "Ifit1"]


def expression(folder, d):
    scores = []
    for f in ["allen.h5ad", "allen_lps.h5ad"]:
        with h5py.File(folder / f) as h:
            keep = np.isin(column(h, "obs/cell_type_annot"), list(TYPES.values()))
            symbols = column(h, "var/feature_name")
            common, _, cols = np.intersect1d(GENES, symbols, return_indices=True)
            x = h["X"][:][keep]
            scores.append(np.column_stack([x[:, cols].sum(1), x[:, list(symbols).index("Ifng")]]))
            ids = column(h, "obs/donor_id")[keep]
            np.testing.assert_array_equal(ids, d["donor_id"][d["lps"] == (f == "allen_lps.h5ad")])
    return np.vstack(scores), " ".join(common)


def measure(d, folder):
    rows = []
    tests = []
    prox = []
    expr, signature = expression(folder, d)
    old = d["age"] == "90wk"
    coarse = np.array([REGIONS[k] for k in d["region"]])
    for j, ct in enumerate(TYPES):
        for age, area in [(age, "all") for age in ("4wk", "24wk", "90wk")] + [
            ("90wk", a) for a in sorted(set(REGIONS.values()))
        ]:
            mask = (d["cell"] == j) & (d["age"] == age)
            if area != "all":
                mask &= coarse == area
            case = mask & d["lps"]
            ctrl = mask & ~d["lps"]
            row = dict(
                age=age, region=area, cell_type=ct, controls=int(ctrl.sum()), lps=int(case.sum())
            )
            for rule in ("shared", "separate"):
                y = d[rule]
                row[rule] = (
                    np.median(y[case]) - np.median(y[ctrl])
                    if case.sum() >= 50 and ctrl.any()
                    else None
                )
            rows.append(row)
            if age != "90wk":
                continue
            if (area != "all" and ct in ["OPC", "Oligodendrocyte"]) or (
                area == "all" and ct == "T cell"
            ):
                score = expr[:, int(ct == "T cell")]
                a, b = score[ctrl], score[case]
                u, p = mannwhitneyu(a, b)
                tests.append(
                    dict(
                        cell_type=ct,
                        region=area,
                        genes="Ifng" if ct == "T cell" else signature,
                        control_cells=len(a),
                        lps_cells=len(b),
                        control_mean=np.mean(a, dtype=float),
                        lps_mean=np.mean(b, dtype=float),
                        u=u,
                        p=p,
                    )
                )
    radii = json.loads((here / "allen_distances.json").read_text())
    for arm in [False, True]:
        sub = {k: v[old & (d["lps"] == arm)] for k, v in d.items()}
        group = groups(sub, "separate")
        t = list(TYPES).index("T cell")
        labels = assign(sub, group, radii)[0][t]
        values = center(sub["shared"], sub["cell"], group)
        for j, ct in enumerate(TYPES):
            lab = labels[sub["cell"] == j]
            y = values[sub["cell"] == j]
            a, b = y[lab == 1], y[lab == -1]
            effect = None
            if min(len(a), len(b)) > 10:
                sd = np.sqrt((len(a) * np.var(a) + len(b) * np.var(b)) / (len(a) + len(b)))
                effect = (np.mean(a) - np.mean(b)) / sd
            prox.append(
                dict(
                    group="LPS" if arm else "Control",
                    target=ct,
                    near=len(a),
                    far=len(b),
                    effect=effect,
                )
            )
    return rows, tests, prox


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("reference", type=Path)
    args = p.parse_args()
    rows, tests, prox = measure(load_scores(args.reference), args.folder)
    for name, data in [
        ("allen_regions", rows),
        ("allen_expression", tests),
        ("allen_old_proximity", prox),
    ]:
        write(here / "extended/results" / (name + ".csv"), data)
    for arm in ("Control", "LPS"):
        print(
            arm,
            np.mean([p["effect"] for p in prox if p["group"] == arm and p["effect"] is not None]),
        )
