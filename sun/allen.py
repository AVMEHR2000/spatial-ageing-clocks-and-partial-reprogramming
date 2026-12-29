"""Evaluate Sun et al. Table S12 point estimates on Allen et al. CELLxGENE data."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from run import acquire, here  # isort: skip

import h5py
import numpy as np
from allen_spage import pseudobulk, spage
from check import index, read, table, write
from prepare import transition
from sensitivity import spatial_block

TYPES = {
    "Astrocyte": "Astro",
    "Endothelial": "Endo",
    "Macrophage": "Macro",
    "Microglia": "Micro",
    "Neuron-Excitatory": "ExN",
    "Neuron-MSN": "MSN",
    "Oligodendrocyte": "Olig",
    "OPC": "OPC",
    "Pericyte": "Peri",
    "T cell": "T cell",
}
AGES = {"Old": "90wk", "Young": "24wk", "Juvenile": "4wk"}
HISTORICAL = {"ENSMUSG00000015852": ("Fcrl2", "Fcrls")}
SHEETS = {"main": 1, "mean": 2, "filtered": 3}


def column(f, name):
    x = f[name]
    if isinstance(x, h5py.Dataset):
        return x.asstr()[:] if x.dtype.kind == "O" else x[:]
    codes = x["codes"][:]
    if codes.min() < 0:
        raise ValueError(f"Missing labels in {name}")
    return x["categories"].asstr()[:][codes]


def match_symbols(ids, symbols):
    names = np.array(symbols, dtype=object)
    for code, (current, old) in HISTORICAL.items():
        hit = np.flatnonzero(ids == code)
        if len(hit) != 1 or names[hit[0]] != current or old in names:
            raise ValueError("Check Ensembl ID and the two release-specific gene names")
        names[hit[0]] = old
    return names


def references(root):
    entries = []
    for sheet, num in SHEETS.items():
        for panel, source, comparison, ct, value, low, high in table(root, 12, num)[1:]:
            if not source or "Allen et al." not in source:
                continue
            assay = "snRNA" if source.startswith("Single-nuclei") else "MERFISH"
            entries.append(
                {
                    "sheet": sheet,
                    "assay": assay,
                    "cell_type": ct,
                    "comparison": comparison,
                    "published": value,
                    "paper_low": low,
                    "paper_high": high,
                }
            )
    index(entries, "sheet", "assay", "cell_type", "comparison")
    if len(entries) != 122 or {r["cell_type"] for r in entries} != set(TYPES):
        raise ValueError("Unexpected Allen rows in Table S12")
    return entries


def contrast(scores, ages, treatment, comparison):
    if comparison == "LPS vs Control":
        first, second = [(ages == "90wk") & (treatment == v) for v in (True, False)]
    else:
        first, second = [(ages == AGES[label]) & ~treatment for label in comparison.split(" vs ")]
    if not first.any() or not second.any() or np.any(first & second):
        raise ValueError("Invalid comparison groups")
    return np.median(scores[first]) - np.median(scores[second])


def compare(refs, variant, ages, treatment, scores, shared, vectors=None):
    if not np.isfinite(scores).all():
        raise ValueError("Nonfinite prediction")
    result = []
    for row in refs:
        diff = contrast(scores, ages, treatment, row["comparison"])
        result.append(
            {
                **row,
                "variant": variant,
                "shared_genes": shared,
                "principal_vectors": vectors,
                "months": diff,
                "error": diff - row["published"],
                "match_3sf": float(f"{diff:.3g}") == row["published"],
            }
        )
    return result


def nuclei(path, weights, refs):
    genes = np.array([r["gene"] for r in weights])
    with h5py.File(path) as f:
        ids = column(f, "var/_index")
        symbols = column(f, "var/feature_name")
        historical = match_symbols(ids, symbols)
        common, model_idx, cols = np.intersect1d(genes, historical, return_indices=True)
        age, donor, types = [column(f, "obs/" + k) for k in ("age", "donor_id", "cell_type_annot")]
        if len(common) != 295 or not np.array_equal(np.unique(age), ["4wk", "90wk"]):
            raise ValueError("Unexpected single-nucleus input")
        # Slice the dense matrix in row blocks rather than loading all features at once.
        dataset = f["X"]
        x = np.vstack([dataset[i : i + 1024][:, cols] for i in range(0, len(age), 1024)]).astype(
            float
        )
    results = []
    for name, code in TYPES.items():
        bulk, ages = [], []
        for d in np.unique(donor):
            mask = (donor == d) & (types == code)
            if not mask.any():
                continue
            if len(np.unique(age[mask])) != 1:
                raise ValueError("Ambiguous donor age")
            y, _ = pseudobulk(x[mask])
            bulk.append(y)
            ages.extend([age[mask][0]] * len(y))
        values = np.vstack(bulk)
        beta = np.array([float(r[name]) for r in weights])[model_idx]
        subset = [r for r in refs if r["cell_type"] == name and r["assay"] == "snRNA"]
        for variant, keep in [
            ("symbol", symbols[cols] == common),
            ("identifier", np.ones(len(common), bool)),
        ]:
            # In notebook 3E the default is mean imputation. The same constant
            # is added to both medians, so only the shared genes are needed.
            scores = values[:, keep] @ beta[keep]
            results.extend(
                compare(
                    subset,
                    variant,
                    np.array(ages),
                    np.zeros(len(ages), bool),
                    scores,
                    int(keep.sum()),
                )
            )
    return results


def load_spatial(root, genes):
    blocks = []
    shared = None
    for lps, filename in enumerate(("allen.h5ad", "allen_lps.h5ad")):
        with h5py.File(root / filename) as f:
            names = column(f, "var/feature_name")
            common, _, cols = np.intersect1d(genes, names, return_indices=True)
            if len(common) != 75 or (shared is not None and not np.array_equal(common, shared)):
                raise ValueError("Inconsistent MERFISH gene panels")
            shared = common
            block = {
                k: column(f, "obs/" + k) for k in ("donor_id", "age", "slice", "cell_type_annot")
            }
            block["xy"] = f["obsm/X_spatial_coords"][:]
            if f["X"].dtype != np.dtype("float32"):
                raise ValueError("Check MERFISH storage precision")
            block["x"] = f["X"][:][:, cols].astype(float)
            block["lps"] = np.full(len(block["x"]), bool(lps))
            blocks.append(block)
    data = {key: np.concatenate([b[key] for b in blocks]) for key in blocks[0]}
    return data, shared


def partition(donor, section, lps, variant):
    # A tuple key avoids accidental collisions between donor and section digits.
    if variant == "by_donor":
        keys = zip(lps, donor, strict=True)
    elif variant == "separate":
        keys = zip(lps, donor, section, strict=True)
    elif variant == "shared":
        keys = zip(donor, section, strict=True)
    else:
        raise ValueError(variant)
    codes = {}
    return np.array([codes.setdefault(k, len(codes)) for k in keys])


def edge_counts(graph, lps, section):
    row, col = graph.nonzero()
    use = row != col
    row, col = row[use], col[use]
    cross = lps[row] != lps[col]
    # The propagation update is graph @ X. Row indexes the cell receiving input.
    return {
        "directed_edges": len(row),
        "cross_slice": int(np.sum(section[row] != section[col])),
        "cross_cohort": int(cross.sum()),
        "receiving_cells": len(np.unique(row[cross])),
        "receiving_controls": len(np.unique(row[cross & ~lps[row]])),
    }


def smooth_groups(data, variant, name):
    donor, sl, lps, xy, x = [data[k] for k in ("donor_id", "slice", "lps", "xy", "x")]
    keys = partition(donor, sl, lps, variant)
    y = np.empty_like(x)
    rows = []
    for key in np.unique(keys):
        take = keys == key
        if len(np.unique(data["age"][take])) != 1:
            raise ValueError("Multiple ages in one graph")
        points = xy[take]
        graph = transition(points, 20)
        counts = edge_counts(graph, lps[take], sl[take])
        rows.append(
            {
                "variant": variant,
                "cell_type": name,
                "donor": donor[take][0],
                "slice": "all" if variant == "by_donor" else sl[take][0],
                "age": data["age"][take][0],
                "controls": int((~lps[take]).sum()),
                "lps": int(lps[take].sum()),
                **counts,
            }
        )
        y[take] = spatial_block(x[take], points, 20)
    return y, rows


def spatial_type(name, data, genes, cache, refs):
    take = data["cell_type_annot"] == TYPES[name]
    d = {k: v[take] for k, v in data.items()}
    rows, graphs = [], []
    for panel in [300, 220]:
        with np.load(cache / f"{panel}_{name}.npz") as f:
            bank = dict(f)
        common, i, j = np.intersect1d(bank["genes"], genes, return_indices=True)
        if len(common) < 15 or bank["beta"].shape != (panel,):
            raise ValueError("Incompatible reference")
        sheet = "main" if panel == 300 else "filtered"
        match = [r for r in refs if r["cell_type"] == name and r["assay"] == "MERFISH"]
        inputs = {**d, "x": d["x"][:, j]}
        for variant in (
            ["by_donor", "separate", "shared"] if panel == 300 else ["separate", "shared"]
        ):
            precise, counts = smooth_groups(inputs, variant, name)
            # clock_preprocessing writes the smoothed values into a copy of
            # the input matrix. Keep its float32 storage for the SpaGE z-scores.
            x = np.ascontiguousarray(precise, dtype=np.float32)
            if panel == 300:
                graphs.extend(counts)
                # The mean-imputation arm isolates the graph from SpaGE.
                scores = x @ bank["beta"][i]
                rows.extend(
                    compare(
                        [r for r in match if r["sheet"] == "mean"],
                        variant,
                        d["age"],
                        d["lps"],
                        scores,
                        len(i),
                    )
                )
            if variant == "by_donor":
                continue
            scores, k = spage(x, bank, i)
            target = [r for r in match if r["sheet"] == sheet]
            rows.extend(compare(target, variant, d["age"], d["lps"], scores, len(i), k))
            if variant == "shared":
                scores, k = spage(precise, bank, i)
                rows.extend(compare(target, "float64", d["age"], d["lps"], scores, len(i), k))
            if variant == "shared" and panel == 300:
                scores, k = spage(x, bank, i, full=True)
                rows.extend(compare(target, "full_pca", d["age"], d["lps"], scores, len(i), k))
    print(
        name,
        sum(r["match_3sf"] for r in rows if r["variant"] == "shared"),
        "of",
        sum(r["variant"] == "shared" for r in rows),
        flush=True,
    )
    return rows, graphs


def summary(rows):
    results = []
    for key in sorted({(r["assay"], r["sheet"], r["variant"]) for r in rows}):
        part = [r for r in rows if (r["assay"], r["sheet"], r["variant"]) == key]
        errors = np.abs([r["error"] for r in part])
        results.append(
            {
                "assay": key[0],
                "sheet": key[1],
                "variant": key[2],
                "matches": sum(r["match_3sf"] for r in part),
                "total": len(part),
                "mean_abs_error": np.mean(errors),
                "max_abs_error": np.max(errors),
            }
        )
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("cache", type=Path)
    parser.add_argument("--models", type=Path, default=here / "results")
    parser.add_argument("--output", type=Path, default=here / "results")
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--download", action="store_true")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    acquire(args.folder, args.download, "allen_inputs.json")
    refs = references(args.folder)
    weights = read(args.models, "coefficients")
    sn = nuclei(args.folder / "allen_sn.h5ad", weights, refs)
    write(args.output / "allen_nuclei.csv", sn)
    data, genes = load_spatial(args.folder, [r["gene"] for r in weights])
    names = sorted(TYPES, key=lambda k: -int((data["cell_type_annot"] == TYPES[k]).sum()))
    with ThreadPoolExecutor(args.workers) as pool:
        results = list(
            pool.map(lambda name: spatial_type(name, data, genes, args.cache, refs), names)
        )
    rows = [row for block, _ in results for row in block]
    graphs = [row for _, block in results for row in block]
    write(args.output / "allen_spatial.csv", rows)
    write(args.output / "allen_graphs.csv", graphs)
    totals = summary(sn + rows)
    write(args.output / "allen_checks.csv", totals)
    for r in totals:
        print(r["assay"], r["sheet"], r["variant"], r["matches"], "of", r["total"], flush=True)


if __name__ == "__main__":
    main()
