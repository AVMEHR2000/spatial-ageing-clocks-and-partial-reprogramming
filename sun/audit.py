"""Audit the Figure 5 tests and count checked results in the published tables."""

import argparse
import json
from itertools import pairwise
from pathlib import Path
from tempfile import TemporaryDirectory

from run import acquire, here  # isort: skip

import h5py
import numpy as np
import openpyxl
from check import index, read, table, write
from prepare import labels
from scipy.stats import mannwhitneyu, wilcoxon
from verify_neural import check

# Transcribed from Figure 5e, k and l. The workbook supplies measurements only.
PRINTED = {
    ("5e", "CC"): 0.016,
    ("5e", "CTX"): 0.0078,
    ("5e", "STR"): 0.078,
    ("5e", "VEN"): 0.0078,
    ("5k", "VEN"): 0.0079,
    ("5l", "VEN"): 0.016,
}


def paired(values, first, second):
    groups = {first: {}, second: {}}
    for mouse, name, intensity in values:
        if name not in groups or mouse in groups[name] or not np.isfinite(intensity):
            raise ValueError("Invalid group, duplicate mouse or nonfinite intensity")
        groups[name][mouse] = intensity
    if not groups[first] or groups[first].keys() != groups[second].keys():
        raise ValueError("Both summaries must be available for each animal")
    ids = sorted(groups[first])
    return tuple(np.array([groups[g][m] for m in ids]) for g in (first, second))


def intensity(path):
    book = openpyxl.load_workbook(path, read_only=True, data_only=True)
    try:
        rows = list(book.active.values)
    finally:
        book.close()
    results = []
    for (panel, region), printed in PRINTED.items():
        if panel == "5e":
            protein, first, second = "STAT1", "Near", "Not Near"
            values = [(m, g, v) for m, s, g, v in rows[2:64] if s == region]
        elif panel == "5k":
            protein, first, second = "CD9", "Positive", "Negative"
            values = [r[:3] for r in rows[69:79]]
        else:
            protein, first, second = "CPT1A", "Near", "Not Near"
            values = [r[:3] for r in rows[85:95]]
        x, y = paired(values, first, second)
        signed = wilcoxon(x, y, alternative="two-sided")
        independent = mannwhitneyu(x, y, alternative="two-sided")
        # Follow the panel legend and notebook 6E. Show both tests to make the
        # discrepancy with the STAT1 test named in the Results section auditable.
        if panel == "5e":
            test, result = "Wilcoxon signed-rank", signed
        else:
            test, result = "Mann-Whitney U", independent
        results.append(
            {
                "panel": panel,
                "region": region,
                "protein": protein,
                "first": first,
                "second": second,
                "mice": len(x),
                "mean_first": x.mean(),
                "mean_second": y.mean(),
                "higher_in_first": int((x > y).sum()),
                "legend_test": test,
                "statistic": result.statistic,
                "p": result.pvalue,
                "printed": printed,
                "matches_2sf": float(f"{result.pvalue:.2g}") == printed,
                "paired_p": signed.pvalue,
                "unpaired_p": independent.pvalue,
            }
        )
    return results


def contrast_audit(root, results, baseline, sheet):
    published = [r for r in table(root, 12, sheet)[1:] if r[1] and r[4] is not None]
    lookup = {(r[1], r[2], r[3]): r for r in published}
    if len(lookup) != len(published):
        raise ValueError("Duplicate Table S12 comparison")
    sources = {"3d": "Exercise MERFISH dataset", "3e": "Partial Reprogramming MERFISH dataset"}
    if sheet == 1:
        sources["2e"] = next(r[1] for r in published if r[0] == "2e")
        observed = read(baseline, "contrasts")
    else:
        observed = read(results, "filtered_contrasts")
    index(observed, "panel", "comparison", "cell_type")
    correct = 0
    for row in observed:
        key = (sources[row["panel"]], row["comparison"], row["cell_type"])
        ref, low, high = lookup[key][4:7]
        if (float(row["published"]), float(row["paper_low"]), float(row["paper_high"])) != (
            ref,
            low,
            high,
        ):
            raise ValueError("Comparison or published limits assigned to the wrong row")
        correct += float(f"{float(row['months']):.3g}") == ref
    return correct, len(observed), len(lookup)


def validate_neural(root, results):
    """Repeat the two neural fits with direct panel normalization and LassoCV."""
    refs = index(read(results, "filtered_clocks"), "cell_type")
    selected = [r[0] for r in table(root, 7)[1:]]
    with TemporaryDirectory(dir=root, prefix="validate-") as tmp:
        scratch = Path(tmp)
        with h5py.File(root / "aging_coronal.h5ad") as f:
            names, mid = labels(f, "mouse_id")
            types, ct = labels(f, "celltype")
            xy = f["obsm/spatial"][:]
            ages = f["obs/age"][:]
            genes = f["var/_index"].asstr()[:]
            keep = np.isin(genes, selected)
            edges = np.r_[0, np.flatnonzero(np.diff(mid)) + 1, len(mid)]
            if len(names) != len(edges) - 1 or len(np.unique(mid[edges[:-1]])) != len(names):
                raise ValueError("Noncontiguous mouse IDs")
            mice = [{"age": ages[i]} for i in edges[:-1]]
            d = {"types": types, "ct": ct, "xy": xy, "edges": edges, "mice": mice}
            for i, (a, b) in enumerate(pairwise(edges)):
                counts = f["X"][a:b]
                for name in ("NSC", "Neuroblast"):
                    c = list(types).index(name)
                    x = counts[ct[a:b] == c][:, keep]
                    # Normalize original counts directly. The common cell volume cancels.
                    totals = x.sum(axis=1, keepdims=True)
                    if np.any(totals <= 0):
                        raise ValueError("Empty neural cell after gene selection")
                    np.save(scratch / f"{i}_{c}.npy", np.log1p(250 * x / totals))
        checks = [
            check(dict(refs[name,], neighbours=20), d, scratch) for name in ("NSC", "Neuroblast")
        ]
    write(results / "filtered_validation.csv", checks)


def audit(root, results, baseline):
    tests = intensity(root / "fig5.xlsx")
    write(results / "figure5_intensity.csv", tests)
    genes = read(results, "gene_age")
    index(genes, "gene", "cell_type")
    counts = [r for r in read(results, "filtered_proximity") if r["S16_count"]]
    report = []

    def add(source, matches, checked, available, rule):
        report.append(
            {
                "source": source,
                "matches": matches,
                "checked": checked,
                "available": available,
                "unchecked": available - checked,
                "criterion": rule,
            }
        )

    add(
        "S7 gene associations",
        sum(float(r["max_error"]) < 1e-10 for r in genes),
        len(genes),
        18 * (len(table(root, 7)) - 1),
        "rho, p and both interval limits within 1e-10",
    )
    for sheet, label in [(1, "main"), (3, "filtered")]:
        add(
            "S12 " + label,
            *contrast_audit(root, results, baseline, sheet),
            "Median difference at three significant figures, point estimates only",
        )
    add(
        "S16 near counts",
        sum(r["near"] == r["S16_count"] for r in counts),
        len(counts),
        sum(len(r) - 1 for r in table(root, 16)[1:]),
        "Exact count",
    )
    add(
        "Figure 5e, k, l",
        sum(r["matches_2sf"] for r in tests),
        len(tests),
        len(PRINTED),
        "Two significant figures using the tests in the legend",
    )
    ranking = json.loads((here / "figure_s7b.json").read_text())
    means = sorted(read(results, "filtered_summary"), key=lambda r: -float(r["mean_220"]))
    matches = sum(r["effector"] == label for r, label in zip(means, ranking, strict=True))
    add("Supplementary Figure 7b", matches, len(means), len(ranking), "Descending rank only")
    write(results / "followup_checks.csv", report)
    for r in report:
        print(r["source"], r["matches"], "matches in", r["checked"], "checked of", r["available"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--baseline", type=Path, default=here / "results")
    parser.add_argument("--output", type=Path, default=here / "results")
    args = parser.parse_args()
    acquire(args.folder, False, "followup_inputs.json")
    audit(args.folder, args.output, args.baseline)
    validate_neural(args.folder, args.output)


if __name__ == "__main__":
    main()
