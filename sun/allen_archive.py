"""Optional comparison of September 2023 metadata with the current Allen input files."""

import argparse
import io
import json
import time
from concurrent.futures import ThreadPoolExecutor
from http.client import HTTPException
from pathlib import Path
from urllib.request import Request, urlopen

from run import acquire, here  # isort: skip

import h5py
import numpy as np
from check import read, write

from allen import column


class Archive(io.RawIOBase):
    """Read only requested blocks of a versioned public H5AD file."""

    def __init__(self, asset):
        self.url = asset["url"]
        self.size = asset["filesize"]
        self.position = 0
        self.block = 512 * 1024
        self.cache = {}

    def tell(self):
        return self.position

    def seek(self, offset, whence=0):
        self.position = [0, self.position, self.size][whence] + offset
        return self.position

    def readinto(self, buf):
        n = 0
        while n < len(buf) and self.position < self.size:
            i, j = divmod(self.position, self.block)
            if i not in self.cache:
                start = i * self.block
                end = min(start + self.block, self.size) - 1
                request = Request(self.url, headers={"Range": f"bytes={start}-{end}"})
                for attempt in range(4):
                    try:
                        with urlopen(request, timeout=60) as response:
                            if (
                                response.status != 206
                                or response.headers.get("Content-Range")
                                != f"bytes {start}-{end}/{self.size}"
                            ):
                                raise ValueError("Unexpected archived byte range")
                            payload = response.read()
                            if len(payload) != end - start + 1:
                                raise ValueError("Incomplete archived block")
                            self.cache[i] = payload
                        break
                    except (OSError, HTTPException):
                        if attempt == 3:
                            raise
                        time.sleep(2**attempt)
            part = self.cache[i][j : j + len(buf) - n]
            buf[n : n + len(part)] = part
            n += len(part)
            self.position += len(part)
        return n


def describe(f, genes, xy_key):
    features = dict(zip(column(f, "var/_index"), column(f, "var/feature_name"), strict=True))
    donor = column(f, "obs/donor_id")
    info = {
        "cells": len(donor),
        "features": len(features),
        "gene_overlap": len(genes & set(features.values())),
        "ENSMUSG00000015852": features.get("ENSMUSG00000015852"),
        "donors": len(np.unique(donor)),
        "slice_keys": None,
        "donor12_slices": None,
    }
    arrays = {"donor_id": donor}
    if "slice" in f["obs"]:
        section = column(f, "obs/slice")
        info["slice_keys"] = len(set(zip(donor, section)))
        info["donor12_slices"] = ",".join(
            np.unique(section[donor == "MsBrainAgingSpatialDonor_12"])
        )
        arrays.update(section=section, xy=f["obsm/" + xy_key][:])
    return info, arrays


def inspect(root, name, asset, genes):
    with h5py.File(root / name) as f:
        current, a = describe(f, genes, "X_spatial_coords")
    with Archive(asset) as src, h5py.File(src, "r") as f:
        previous, b = describe(f, genes, "X_spatial")
    matches = {
        k + "_unchanged": np.array_equal(a[k], b[k]) if k in a else None
        for k in ("donor_id", "section", "xy")
    }
    return {
        "file": name,
        **{"old_" + k: v for k, v in previous.items()},
        **{"current_" + k: v for k, v in current.items()},
        **matches,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--output", type=Path, default=here / "results")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    acquire(args.folder, False, "allen_inputs.json")
    assets = json.loads((here / "allen_archive.json").read_text())
    genes = {r["gene"] for r in read(here / "results", "coefficients")}
    with ThreadPoolExecutor(3) as pool:
        rows = list(pool.map(lambda name: inspect(args.folder, name, assets[name], genes), assets))
    write(args.output / "allen_metadata.csv", rows)
    for row in rows:
        print(row["file"], row["old_gene_overlap"], row["current_gene_overlap"], flush=True)


if __name__ == "__main__":
    main()
