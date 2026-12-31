"""Apply the Sun single-cell validation procedure to GSE129788 matrices."""

import argparse
import csv
import gzip
from pathlib import Path

from run import here
import numpy as np
from allen_spage import pseudobulk
from check import read, table, write

# Notebook 3E retains NEUR_immature as a distinct category. Use the
# neuroblast and neuronal precursor cluster NRP for the Neuroblast clock.
TYPES = {
    "Astrocyte": "ASC",
    "Microglia": "MG",
    "Oligodendrocyte": "OLG",
    "OPC": "OPC",
    "Ependymal": "EPC|HypEPC",
    "Neuroblast": "NRP",
    "NSC": "NSC",
    "Macrophage": "MAC",
}


def sample(f, genes):
    with gzip.open(f, "rt") as stream:
        ids = stream.readline().strip().split("\t")
        columns = {}
        for line in stream:
            gene, values = line.split("\t", 1)
            if gene in genes:
                if gene in columns:
                    raise ValueError(f"Duplicated symbol {gene}")
                columns[gene] = np.fromstring(values, sep="\t")
    shared = sorted(columns)
    x = np.stack([columns[k] for k in shared], axis=1)
    if x.shape != (len(ids), 264) or not np.isfinite(x).all():
        raise ValueError(f"Check expression matrix {f.name}")
    return ids, shared, x


def run(root, external):
    with gzip.open(external / "xmeta.gz", "rt") as f:
        meta = {
            r["NAME"].removeprefix("Aging_mouse_brain_portal_data_"): r
            for r in csv.DictReader(f, delimiter="\t")
            if r["NAME"] != "TYPE"
        }
    weights = {r["gene"]: r for r in read(here / "results", "coefficients")}
    files = sorted(external.glob("GSM37221*_10X.txt.gz"))
    if len(files) != 16 or len(meta) != 37069:
        raise ValueError("Check GSE129788 sample set")
    scores = {name: {"young": [], "old": []} for name in TYPES}
    restricted = {"young": [], "old": []}
    seen = set()
    counts = []
    genes = None
    for f in files:
        ids, shared, x = sample(f, weights)
        if genes is not None and genes != shared:
            raise ValueError("Inconsistent shared genes")
        genes = shared
        if seen.intersection(ids) or len(set(ids)) != len(ids):
            raise ValueError("Repeated barcodes")
        seen.update(ids)
        (age,) = {meta[k]["animal_type"] for k in ids}
        cluster = np.array([meta[k]["cluster"] for k in ids])
        for name, label in TYPES.items():
            sub = x[np.isin(cluster, label.split("|"))]
            if name == "Ependymal" and (cluster == "EPC").any():
                check, _ = pseudobulk(x[cluster == "EPC"])
                restricted[age].append(check @ np.array([float(weights[g][name]) for g in genes]))
            if not len(sub):
                continue
            bulk, _ = pseudobulk(sub)
            value = bulk @ np.array([float(weights[g][name]) for g in genes])
            scores[name][age].append(value)
            counts.append(
                dict(
                    sample=f.name.split("_")[0],
                    group=age,
                    cluster=label,
                    cell_type=name,
                    cells=len(sub),
                    pseudobulks=len(value),
                )
            )
    if seen != meta.keys():
        raise ValueError("Metadata mismatch")
    rows = []
    for i, arm in [(1, "main"), (2, "mean")]:
        for row in table(root, 12, i)[1:]:
            if "Ximerakis" not in str(row[1]):
                continue
            ct = row[3]
            y, o = scores[ct]["young"], scores[ct]["old"]
            diff = float(np.median(np.concatenate(o)) - np.median(np.concatenate(y)))
            rows.append(
                dict(
                    sheet=arm,
                    cell_type=ct,
                    cluster=TYPES[ct],
                    young_samples=len(y),
                    old_samples=len(o),
                    genes=len(genes),
                    months=diff,
                    paper=row[4],
                    match_3sf=float(format(diff, ".3g")) == row[4],
                )
            )
    secondary = float(
        np.median(np.concatenate(restricted["old"]))
        - np.median(np.concatenate(restricted["young"]))
    )
    print("EPC alone", secondary)
    return rows, counts


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("external", type=Path)
    args = p.parse_args()
    rows, counts = run(args.folder, args.external)
    for row in rows[:8]:
        print(row["cell_type"], row["months"], row["paper"])
    write(here / "extended/results/ximerakis.csv", rows)
    write(here / "extended/results/ximerakis_samples.csv", counts)
