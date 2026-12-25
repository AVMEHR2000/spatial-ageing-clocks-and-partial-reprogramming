"""Compare predictions and composition with the published coronal results."""

import csv
import io
import json
import zipfile
from pathlib import Path

import numpy as np
import openpyxl
from scipy.stats import pearsonr


def read(out, name):
    with (out / (name + ".csv")).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def write(path, rows):
    with path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def table(root, number, sheet=0):
    with zipfile.ZipFile(root / "supp.zip") as archive:
        (name,) = [n for n in archive.namelist() if f"TableS{number}_" in n]
        book = openpyxl.load_workbook(
            io.BytesIO(archive.read(name)), read_only=True, data_only=True
        )
        try:
            return list(book.worksheets[sheet].values)
        finally:
            book.close()


def index(rows, *keys):
    lookup = {tuple(r[k] for k in keys): r for r in rows}
    if len(lookup) != len(rows):
        raise ValueError(f"Duplicate records for {keys}")
    return lookup


def check(root, out):
    tests = []

    def record(label, count, total, rule):
        print(f"{label}  {count}/{total}")
        tests.append(
            {"comparison": label, "matching": int(count), "total": total, "criterion": rule}
        )

    mice = read(out, "mice")
    mouse_ids = [m["mouse"] for m in mice]
    ages = np.array([float(m["age"]) for m in mice])
    filtered = {str(r[1]): r[-1] for r in table(root, 3, 1)[1:] if r[0] == "aging_coronal"}
    samples = {str(r[0]): r for r in table(root, 4)[1:] if r[3] == "aging_coronal"}
    if set(mouse_ids) != set(samples) or set(mouse_ids) != set(filtered) or len(mice) != 20:
        raise ValueError("Unexpected mouse identifiers")
    record(
        "Table S3",
        sum(int(m["cells"]) == filtered[m["mouse"]] for m in mice),
        20,
        "Final cell count",
    )
    record(
        "Table S4",
        sum(
            (float(m["age"]), m["slide"], int(m["cells"]))
            == (samples[m["mouse"]][1], str(samples[m["mouse"]][2]), samples[m["mouse"]][-1])
            for m in mice
        ),
        20,
        "Age, slide and final cell count",
    )

    fractions = index(read(out, "fractions"), "mouse", "region", "cell_type")
    header, *refs = table(root, 6, 1)
    results = []
    for j in range(1, len(header), 4):
        region = header[j].split(" (")[0]
        for ref in refs:
            cell = ref[0]
            x = np.array([float(fractions[m, region, cell]["fraction"]) for m in mouse_ids])
            corr = pearsonr(ages, x)
            lo, hi = corr.confidence_interval()
            values = [corr.statistic, corr.pvalue, lo, hi]
            err = np.max(abs(np.array(values) - ref[j : j + 4]))
            results.append(
                {
                    "region": region,
                    "cell_type": cell,
                    "r": values[0],
                    "p": values[1],
                    "low": lo,
                    "high": hi,
                    "published_r": ref[j],
                    "max_abs_difference": err,
                }
            )
    write(out / "composition.csv", results)
    record(
        "Table S6",
        sum(x["max_abs_difference"] < 1e-10 for x in results),
        90,
        "Correlation, p-value and both interval limits within 1e-10 per row",
    )

    published = json.loads(Path(__file__).with_name("figure2b.json").read_text())
    metrics = index(read(out, "clocks"), "cell_type", "method")
    estimates = index(read(out, "mouse_predictions"), "cell_type", "method", "mouse")
    fields = ["r", "low", "high", "mouse_r", "mouse_low", "mouse_high"]
    if len(metrics) != 36 or len(estimates) != 720 or len(published) != 18:
        raise ValueError("Expected 18 cell types, two methods and 20 mice")
    figure = []
    for cell, reference in published.items():
        for method in ["SingleCell", "SpatialSmooth"]:
            row = metrics[cell, method]
            detail = [estimates[cell, method, m] for m in mouse_ids]
            calc = pearsonr(ages, [float(r["median_prediction"]) for r in detail]).statistic
            if (
                abs(calc - float(row["mouse_r"])) > 1e-10
                or any(
                    r["cells"] != fractions[r["mouse"], "all regions", cell]["cells"]
                    for r in detail
                )
                or sum(int(r["cells"]) for r in detail) != int(row["cells"])
            ):
                raise ValueError(f"Mouse summaries disagree for {cell} {method}")
        for key, reported in zip(fields, reference, strict=True):
            actual = float(metrics[cell, "SpatialSmooth"][key])
            figure.append(
                {
                    "cell_type": cell,
                    "metric": key,
                    "calculated": actual,
                    "published": f"{reported:.2f}",
                    "matches": round(actual, 2) == reported,
                }
            )
    write(out / "figure2b.csv", figure)
    record(
        "Figure 2b",
        sum(r["matches"] for r in figure),
        108,
        "Two Pearson correlations and four interval limits per cell type at two decimals",
    )

    names, *refs = table(root, 10)
    fitted = index(read(out, "coefficients"), "gene")
    if len(fitted) != 300 or {r[0] for r in refs} != {g for (g,) in fitted}:
        raise ValueError("Coefficient gene lists differ")
    errors = []
    for j, cell in enumerate(names[1:], 1):
        for r in refs:
            errors.append(abs(float(fitted[r[0],][cell]) - r[j]))
    record(
        "Table S10",
        sum(e < 1e-10 for e in errors),
        4200,
        "Absolute coefficient difference below 1e-10 for 14 published clocks",
    )
    print("Maximum coefficient discrepancy", max(errors))
    write(out / "agreement.csv", tests)
    if any(t["matching"] != t["total"] for t in tests):
        raise ValueError("See agreement.csv for discrepancies.")
