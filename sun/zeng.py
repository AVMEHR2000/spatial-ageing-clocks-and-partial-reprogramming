"""Compare the Zeng STARmap PLUS validation data with Sun Table S12."""

import argparse
import csv
from pathlib import Path

from run import here
import numpy as np
from allen_spage import spage, pseudobulk
from check import read, table, write
from sensitivity import spatial_block
from transfer import restrict_panel

TYPES = {"Microglia": "Micro", "Endothelial": "Endo", "VSMC": "SMC", "OPC": "OPC"}


def geometry(data):
    cells = {}
    for path in sorted(data.glob("spatial_*months-*.csv")):
        with path.open() as f:
            reader = csv.DictReader(f)
            for row in reader:
                if row["NAME"] == "TYPE":
                    continue
                key = row["NAME"]
                if key in cells or row["label"] != path.stem[8:]:
                    raise ValueError(f"Check identifier {key}")
                cells[key] = row
    with (data / "metadata.csv").open() as f:
        meta = {r["NAME"]: r for r in csv.DictReader(f) if r["NAME"] != "TYPE"}
    if cells.keys() != meta.keys() or len(cells) != 72165:
        raise ValueError("Check Zeng coordinates")
    for key, row in cells.items():
        if any(row[k] != meta[key][k] for k in ("label", "top_level_cell_type")):
            raise ValueError("Check Zeng labels")
    for key in cells:
        cells[key]["region"] = meta[key]["region_merged"]
    return cells


def load(path, cells, wanted):
    genes = {}
    with path.open() as f:
        ids = f.readline().strip().split(",")[1:]
        if len(set(ids)) != len(ids) or set(ids) != cells.keys():
            raise ValueError("Check expression columns")
        for line in f:
            name, values = line.split(",", 1)
            if name in wanted:
                genes[name] = np.fromstring(values, sep=",")
    expr = np.stack(list(genes.values()), axis=1)
    if expr.shape != (72165, 172) or not np.isfinite(expr).all() or expr.min() < 0:
        raise ValueError("Check expression values")
    rows = [cells[k] for k in ids]
    return (
        np.array(list(genes)),
        expr,
        np.array([[float(c["X"]), float(c["Y"])] for c in rows]),
        np.array([c["top_level_cell_type"] for c in rows]),
        np.array([c["label"] for c in rows]),
        np.array([c["region"] for c in rows]),
    )


def reference(cache, ct, panel, models):
    params = read(models, "transfer_parameters" if panel == 300 else "filtered_parameters")
    params = [p for p in params if p["term"] != "(intercept)"]
    genes = [p["term"] for p in params]
    with np.load(cache / "aging_coronal.npz") as f:
        c = list(f["celltype_levels"]).index(ct)
        keep = np.isin(f["genes"], genes)
        if list(f["genes"][keep]) != genes or len(genes) != panel:
            raise ValueError("Gene mismatch")
        mid = f["mouse_id"]
        edges = np.r_[0, np.flatnonzero(np.diff(mid)) + 1, len(mid)]
        order = np.argsort(mid[edges[:-1]])
        xy = f["xy"]
        codes = f["celltype"]
    base = []
    for j in order:
        if panel == 300:
            block = np.load(cache / f"aging_coronal_{j}_{c}_spatial.npy")
        else:
            raw = np.load(cache / f"aging_coronal_{j}_{c}_raw.npy")
            cut = slice(edges[j], edges[j + 1])
            block = spatial_block(restrict_panel(np.expm1(raw), keep), xy[cut][codes[cut] == c], 20)
        base.append(pseudobulk(block)[0])
    # Defaults in notebooks 4A, 4C and 7B apply the fitted scaler.
    # The intercept and constant mean-imputed terms cancel in the contrast.
    return dict(
        genes=np.array(genes),
        source=np.vstack(base),
        last_size=len(block),
        beta=np.array([float(p[ct]) for p in params]),
    )


def run(root, external, models, variants):
    refs = {
        (sheet, r[3]): float(r[4])
        for i, sheet in enumerate(["main", "mean", "filtered"], 1)
        for r in table(root, 12, i)[1:]
        if "Zeng" in str(r[1])
    }
    cells = geometry(external)
    results = []
    regional = []
    types_all = {
        **TYPES,
        "Astrocyte": "Astro",
        "Oligodendrocyte": "Oligo",
        "Neuron-Excitatory": "Ex",
    }
    banks = {(ct, p): reference(root / "cache", ct, p, models) for ct in TYPES for p in (300, 220)}
    for ct in types_all.keys() - TYPES.keys():
        banks[ct, 300] = reference(root / "cache", ct, 300, models)
    for variant in variants:
        genes, expr, xy, types, labels, regions = load(
            external / f"expression_matrix_{variant}.csv", cells, set(banks["OPC", 300]["genes"])
        )
        for (ct, panel), bank in banks.items():
            shared, i, j = np.intersect1d(bank["genes"], genes, return_indices=True)
            if len(shared) != {300: 172, 220: 109}[panel]:
                raise ValueError("Check shared panel")
            if ct not in TYPES and variant != "raw":
                continue
            take = (
                types == types_all[ct]
                if ct != "Neuron-Excitatory"
                else np.isin(types, ["CTX-Ex", "CA1", "CA2", "CA3", "DG"])
            )
            sections = labels[take]
            points = xy[take]
            x = expr[take][:, j]
            total = x.sum(1, keepdims=True)
            x = np.log1p(x / np.where(total > 0, total / 250, 1))
            for section in np.unique(sections):
                mask = sections == section
                x[mask] = spatial_block(x[mask], points[mask], 20)
            old = np.char.startswith(sections, "13months")
            case = old & (np.char.find(sections, "-disease-") >= 0)
            ctrl = old & ~case
            for sheet in ["main", "mean"] if panel == 300 else ["filtered"]:
                scores = (x @ bank["beta"][i]) if sheet == "mean" else spage(x, bank, i)[0]
                if variant == "raw" and sheet == "main":
                    for age, area in [(8, "all"), (13, "all")] + [
                        (13, k) for k in ("Cortex", "Corpus Callosum", "Hippocampus")
                    ]:
                        keep = np.char.startswith(sections, str(age) + "months")
                        if area != "all":
                            keep &= regions[take] == area
                        treated = np.char.find(sections, "-disease-") >= 0
                        a = scores[keep & treated]
                        b = scores[keep & ~treated]
                        regional.append(
                            dict(
                                age=age,
                                region=area,
                                cell_type=ct,
                                disease=len(a),
                                control=len(b),
                                months=np.median(a) - np.median(b)
                                if len(a) >= 50 and len(b)
                                else None,
                            )
                        )
                if ct not in TYPES:
                    continue
                delta = float(np.median(scores[case]) - np.median(scores[ctrl]))
                ref = refs[sheet, ct]
                results.append(
                    dict(
                        matrix=variant,
                        sheet=sheet,
                        cell_type=ct,
                        genes=len(shared),
                        disease_cells=int(case.sum()),
                        control_cells=int(ctrl.sum()),
                        months=delta,
                        paper=ref,
                        match_3sf=float(format(delta, ".3g")) == ref,
                    )
                )
    return results, sorted(regional, key=lambda d: (d["cell_type"], d["age"], d["region"]))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("external", type=Path)
    p.add_argument("--matrices", nargs="+", default=["normalized", "raw"])
    p.add_argument("--output", type=Path, default=here / "extended/results")
    args = p.parse_args()
    rows, regional = run(args.folder, args.external, here / "results", args.matrices)
    write(args.output / "zeng.csv", rows)
    if regional:
        write(args.output / "zeng_regions.csv", regional)
    for row in rows:
        print(row["matrix"], row["sheet"], row["cell_type"], round(row["months"], 3), row["paper"])
