"""Shared readers for the processed release and the authors' reference tables."""

import os

for variable in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[variable] = "1"
import csv, io, sys, zipfile, hashlib
from pathlib import Path
import numpy as np
import h5py, openpyxl

ROOT = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else Path("data").resolve()
OUT = Path(__file__).resolve().parent / "results"
OUT.mkdir(exist_ok=True)
CACHE = ROOT / "cache"
CACHE.mkdir(exist_ok=True, parents=True)
files = {
    "aging_coronal": "b5d655873cdca0df67f14c742dc3c971",
    "reprogramming": "c2add110cdf718f6156a2a59c2051a1d",
    "exercise": "b9886abd9478e4f9badb9a083c41994e",
    "aging_sagittal": "9f18551220fbc973e4703c3cce6a8cc7",
}


def datafile(key):
    return ROOT / (key + ".h5ad")


def digest(p, alg="md5"):
    with open(p, "rb") as f:
        return hashlib.file_digest(f, alg).hexdigest()


def save(name, rows):
    if not rows:
        raise ValueError(name)
    with (OUT / (name + ".csv")).open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def table(i, sheet=0):
    with zipfile.ZipFile(ROOT / "supp.zip") as z:
        (nm,) = [n for n in z.namelist() if f"TableS{i}_" in n]
        wb = openpyxl.load_workbook(io.BytesIO(z.read(nm)), read_only=True, data_only=True)
        s = wb.worksheets[sheet] if isinstance(sheet, int) else wb[sheet]
        return list(s.values)


def meta(key):
    with np.load(CACHE / (key + ".npz"), allow_pickle=False) as d:
        return dict(d)


def field(f, k):
    obj = f["obs"][k]
    if isinstance(obj, h5py.Group):
        v = obj["categories"]
        levels = v.asstr()[:] if v.dtype.kind == "O" else v[:]
        c = obj["codes"][:]
        assert c.min() >= 0, k
        return np.asarray(levels, dtype=str), c
    return np.unique(obj.asstr()[:] if obj.dtype.kind == "O" else obj[:], return_inverse=True)


def model(ct):
    with np.load(ROOT / "models" / (ct + ".npz")) as w:
        return dict(w)


def blocks(d):
    bounds = np.r_[0, np.flatnonzero(np.diff(d["mouse_id"])) + 1, len(d["mouse_id"])]
    assert len(bounds) == 1 + len(d["mouse_id_levels"])
    for j, (a, b) in enumerate(zip(bounds[:-1], bounds[1:])):
        yield j, slice(a, b)


def level(d, key, i):
    return d[key + "_levels"][d[key][i]]


def matrix(key, j, c, method):
    return CACHE / f"{key}_{j}_{c}_{method}.npy"
