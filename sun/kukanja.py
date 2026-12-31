"""Regional disease contrasts and T-cell proximity in the Kukanja ISS brain sections."""

import argparse
from pathlib import Path
import h5py
import numpy as np
from scipy.sparse import csc_matrix
from scipy.spatial import Delaunay
from allen import column
from allen_proximity import nearest
from allen_spage import spage
from check import table, write
from matching import select_groups
from proximity import statistics
from run import here
from sensitivity import spatial_block
from zeng import reference

# Notebook 5E. Only these five target types have both a viable clock
# in notebook 4A and membership in the restricted proximity list.
RADII = {
    "CC": 160.3543410056812,
    "Ctx": 156.86101330978414,
    "Meninges": 190.07040645993268,
    "SN_HY_SI": 139.57655479131208,
    "Striatum": 150.29463910644205,
    "Ventricle": 115.92200524181204,
}
LABELS = {
    "Microglia": ["MiGL", "DA-MiGL"],
    "OPC": ["OPC/COP", "DA-OPC/COP"],
    "Neuron-Excitatory": ["Neu-Ex-Glu"],
    "Macrophage": ["CAM"],
    "Pericyte": ["Per"],
}


def load(path):
    with h5py.File(path) as f:
        keep = column(f, "obs/region") == "B"
        g = f["X"]
        mat = csc_matrix((g["data"][:], g["indices"][:], g["indptr"][:]), shape=g.attrs["shape"])
        genes = f["var/Gene"].asstr()[:].astype(str)
        d = {
            k: column(f, "obs/" + k)[keep].astype(str)
            for k in ("sample_id", "condition", "compartment", "Annotation 3.5")
        }
        d["xy"] = f["obsm/spatial"][:][keep].astype(float)
    if keep.sum() != 321543 or len(np.unique(d["sample_id"])) != 8:
        raise ValueError("Check whole-brain selection")
    return d, genes, mat[keep].tocsr()


def neighbours(d):
    medians = {k: [] for k in RADII}
    distance = np.full(len(d["xy"]), np.nan)
    for section in np.unique(d["sample_id"]):
        ids = np.flatnonzero((d["sample_id"] == section) & np.isin(d["compartment"], list(RADII)))
        points = d["xy"][ids]
        t = np.flatnonzero(d["Annotation 3.5"][ids] == "T-cell")
        if len(t) >= 2:
            distance[ids] = nearest(points, t)[0]
        for k in RADII:
            xy = points[d["compartment"][ids] == k]
            a, b = Delaunay(xy).vertex_neighbor_vertices
            delta = xy[np.repeat(np.arange(len(xy)), np.diff(a))] - xy[b]
            medians[k].append(np.median(np.linalg.norm(delta, axis=1)))
    for k in RADII:
        np.testing.assert_allclose(np.mean(medians[k]), RADII[k], rtol=0, atol=1e-8)
    return distance, medians


def calculate(root, external):
    d, genes, mat = load(external / "eae.h5ad")
    distance, medians = neighbours(d)
    regional = []
    pairs = []
    for ct, labels in LABELS.items():
        ids = np.flatnonzero(np.isin(d["Annotation 3.5"], labels))
        bank = reference(root / "cache", ct, 300, here / "results")
        common, i, j = np.intersect1d(bank["genes"], genes, return_indices=True)
        if len(common) != 60:
            raise ValueError("Check Kukanja panel")
        x = mat[ids][:, j].toarray().astype(float)
        total = x.sum(1, keepdims=True)
        x = np.log1p(x / np.where(total > 0, total / 250, 1))
        sections = d["sample_id"][ids]
        region = d["compartment"][ids]
        treated = d["condition"][ids] == "EAE"
        dist = distance[ids]
        for section in np.unique(sections):
            sel = sections == section
            x[sel] = spatial_block(x[sel], d["xy"][ids][sel], 20)
        scores, _ = spage(x, bank, i)
        near, far = [], []
        for section in np.unique(sections):
            use = (sections == section) & np.isin(region, list(RADII))
            values = scores - np.mean(scores[use])
            for k, cutoff in RADII.items():
                ix = np.flatnonzero(use & (region == k) & np.isfinite(dist))
                n, f = select_groups(dist[ix], cutoff)
                near.extend(values[ix[n]])
                far.extend(values[ix[f]])
        effect = statistics(np.asarray(near), np.asarray(far))[2]
        pairs.append(
            dict(
                target=ct,
                near=len(near),
                far=len(far),
                effect=effect if np.isfinite(effect) else None,
            )
        )
        for k in RADII:
            a = scores[(region == k) & treated]
            b = scores[(region == k) & ~treated]
            regional.append(
                dict(
                    cell_type=ct,
                    region=k,
                    eae=len(a),
                    control=len(b),
                    months=np.median(a) - np.median(b) if len(a) >= 50 and len(b) else None,
                    radius=np.mean(medians[k]),
                    notebook_radius=RADII[k],
                )
            )
    value = np.mean([p["effect"] for p in pairs if p["effect"] is not None])
    (ref,) = [row[1] for row in table(root, 15, 1)[1:] if "Kukanja" in str(row[3])]
    print("Combined target mean", value, "Table S15", ref)
    write(here / "extended/results/kukanja_regions.csv", regional)
    write(here / "extended/results/kukanja_pairs.csv", pairs)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("external", type=Path)
    args = p.parse_args()
    calculate(args.folder, args.external)
