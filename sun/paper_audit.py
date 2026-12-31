"""Compare archived numerical outputs with the tables separately from data reruns."""

import argparse
import json
from itertools import groupby
from pathlib import Path
import numpy as np
from run import here
from check import table, read, write

# Zero-based notebook cell indices in the pinned snapshot, in workbook order.
# The main Allen MERFISH panels have no corresponding printed DIFF block.
BLOCKS = {
    1: [
        ("3E", 10),
        ("3E", 36),
        ("4A", 11),
        ("4A", 23),
        None,
        ("3E", 20),
        ("3E", 29),
        ("4A", 38),
        ("4A", 51),
    ],
    2: [("4C", 11), ("4C", 48), ("4C", 57), ("4C", 13), ("4C", 21)],
    3: [("7B", 15), ("7B", 24), ("7B", 32), ("7B", 34), ("7B", 42)],
}


def differences(root, location):
    prefix, i = location
    (path,) = root.glob(prefix + "_*.ipynb")
    cell = json.loads(path.read_bytes())["cells"][i]
    (text,) = [
        "".join(o["text"]).strip()
        for o in cell["outputs"]
        if "".join(o.get("text", [])).strip().startswith("DIFF:")
    ]
    point, rest = text.split("DIFF LOWER:")
    low, high = rest.split("DIFF UPPER:")
    return list(
        zip(
            *[[float(value) for value in a.split()] for a in [point[len("DIFF:") :], low, high]],
            strict=True,
        )
    )


def align_reruns(output, rows):
    # Join to actual data reruns by sheet, assay, contrast and type, never by estimate.
    candidates = {}
    for name in (
        "contrasts",
        "filtered_contrasts",
        "allen_spatial",
        "allen_nuclei",
        "zeng",
        "ximerakis",
    ):
        external = name in ("zeng", "ximerakis")
        for value in read(output if external else here / "results", name):
            if name == "allen_spatial" and value["variant"] != "shared":
                continue
            if name == "allen_nuclei" and value["variant"] != "identifier":
                continue
            if name == "zeng" and value["matrix"] != "raw":
                continue
            sheet = value.get("sheet", "filtered" if name == "filtered_contrasts" else "main")
            key = (sheet, name, value["cell_type"], value.get("comparison", ""))
            if key in candidates:
                raise ValueError(key)
            candidates[key] = float(value["months"])
    joined = []
    for row in rows:
        dataset = row["dataset"]
        sheet = {"1": "main", "2": "mean", "3": "filtered"}[str(row["sheet"])]
        if "140 genes" in dataset:
            name = None
        elif "Allen" in dataset:
            name = "allen_nuclei" if "nuclei" in dataset else "allen_spatial"
        elif "Zeng" in dataset:
            name = "zeng"
        elif "Ximerakis" in dataset:
            name = "ximerakis"
        else:
            name = "filtered_contrasts" if sheet == "filtered" else "contrasts"
        comparison = "" if name in ("ximerakis", "zeng") else row["comparison"]
        score = candidates.pop((sheet, name, row["cell_type"], comparison)) if name else None
        joined.append(
            dict(
                sheet=sheet,
                dataset=dataset,
                comparison=row["comparison"],
                cell_type=row["cell_type"],
                published=row["published_point"],
                rerun_table=name,
                months=score,
                match_3sf=float(format(score, ".3g")) == row["published_point"] if name else None,
                archived_point_match=row["point_same"],
                archived_low_match=row["low_same"],
                archived_high_match=row["high_same"],
            )
        )
    if candidates:
        raise ValueError(list(candidates))
    write(output / "s12.csv", joined)


def graph_counts(output):
    # Figure 4e,f report separate denominators for each target cell type.
    rows = []
    for suffix in ["", "_stored"]:
        for row in read(output, "graph_changes" + suffix):
            mode = row["mode"]
            reference = {
                "NSC": (2833, 25469),
                "T cell": (1611, 26685),
                "Endothelial": (1623, 26675),
            }
            published = reference[row["celltype"]][int(mode == "add")]
            rows.append(
                dict(
                    edges="stored" if suffix else "pruned",
                    **row,
                    published_n=published,
                    difference=int(row["n"]) - published,
                )
            )
    write(output / "graph_comparison.csv", rows)


def archived(root, output):
    rows = []
    for sheet, locations in BLOCKS.items():
        data = [r for r in table(root, 12, sheet)[1:] if r[4] is not None]
        groups = groupby(data, key=lambda r: r[1])
        for (dataset, block), loc in zip(groups, locations, strict=True):
            block = list(block)
            archived_values = differences(root, loc) if loc else [(None, None, None)] * len(block)
            for record, printed in zip(block, archived_values, strict=True):
                panel, _, contrast, ct, *refs = record[:7]
                result = dict(
                    sheet=sheet,
                    panel=panel,
                    dataset=dataset,
                    comparison=contrast,
                    cell_type=ct,
                    notebook=loc[0] if loc else None,
                    cell=loc[1] if loc else None,
                )
                for k, ref, val in zip(["point", "low", "high"], refs, printed, strict=True):
                    result["published_" + k] = ref
                    result["archived_" + k] = val
                    result[k + "_same"] = ref == val if loc else None
                rows.append(result)
    write(output / "notebook_s12.csv", rows)
    align_reruns(output, rows)
    graph_counts(output)
    for k in ("point", "low", "high"):
        checked = [r for r in rows if r["notebook"]]
        print(k, sum(r[k + "_same"] for r in checked), len(checked))
    checks = []
    for region, cell in [("CB", 44), ("OB", 51)]:
        observed = [r for r in read(output, "sagittal_regions") if r["region"] == region]
        for r, (v, _, _) in zip(observed, differences(root, ("3E", cell)), strict=True):
            score = float(r["difference"])
            checks.append(
                {**r, "notebook_cell": cell, "archived": v, "match_3sf": float(f"{score:.3g}") == v}
            )
    print("Regional contrasts", sum(c["match_3sf"] for c in checks), len(checks))
    write(output / "sagittal_checks.csv", checks)


def proximity(root, output):
    rows = []
    sources = {
        "Coronal": "aging_coronal",
        "Sagittal": "aging_sagittal",
        "Exercise": "exercise",
        "Partial": "reprogramming",
    }
    for sheet in [1, 2]:
        for ct, ref, _, name, *_ in table(root, 15, sheet)[1:]:
            if ref is None:
                continue
            key = name.split()[0]
            value = None
            if key in sources:
                label = "all" if sheet == 1 else "control"
                (value,) = [
                    float(r["effect"])
                    for r in read(output, sources[key] + "_effects")
                    if r["cell_type"] == ct and r["scope"] == label
                ]
            elif key == "Allen":
                label = "all" if sheet == 1 else "controls"
                (value,) = [
                    float(r["mean_effect"])
                    for r in read(here / "results", "allen_proximity_means")
                    if r["scope"] == label
                    and r["effector"] == ct
                    and r["prediction"] == "shared"
                    and r["centering"] == r["matching"] == ("shared" if sheet == 1 else "separate")
                ]
            elif key == "Kukanja":
                value = float(
                    np.mean(
                        [float(r["effect"]) for r in read(output, "kukanja_pairs") if r["effect"]]
                    )
                )
            rows.append(
                dict(
                    sheet=sheet,
                    source=name,
                    cell_type=ct,
                    calculated=value,
                    published=ref,
                    absolute_error=abs(value - ref) if value is not None else None,
                )
            )
    write(output / "s15.csv", rows)
    for row in rows:
        print(row["source"], row["cell_type"], row["absolute_error"])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("--output", type=Path, default=here / "extended/results")
    args = p.parse_args()
    archived(args.folder, args.output)
    proximity(args.folder, args.output)
