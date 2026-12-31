"""Run the extended checks after preparing the Allen references and the core analyses."""

import argparse
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys
import zipfile

from run import acquire, here


def external_data(folder, download):
    acquire(folder, download, "external_inputs.json")
    manifest = json.loads((here / "external_inputs.json").read_text())
    (name,) = [k for k in manifest if k.endswith(".h5ad.zip")]
    dest = folder / "eae.h5ad"
    if not dest.exists():
        tmp = dest.with_suffix(".part")
        with (
            zipfile.ZipFile(folder / name) as archive,
            archive.open(name[:-4]) as source,
            tmp.open("wb") as target,
        ):
            shutil.copyfileobj(source, target)
        tmp.replace(dest)
    with dest.open("rb") as f:
        if hashlib.file_digest(f, "sha256").hexdigest() != manifest[name]["member_sha256"]:
            raise ValueError("Check the extracted EAE matrix")


def run(folder, reference, external, download=False, check_only=False):
    for manifest in ("extended/inputs.json", "pdfs.json", "notebooks.json", "allen_inputs.json"):
        acquire(folder, download, manifest)
    external_data(external, download)
    if not (reference / "allen_scores.npz").is_file():
        raise FileNotFoundError("Run allen_scores.py first. See ALLEN_PROXIMITY.md")
    if check_only:
        return
    subdir = here / "extended"

    def execute(script, *args, base=subdir):
        subprocess.run([sys.executable, "-B", base / (script + ".py"), folder, *args], check=True)

    for task in (
        "weights",
        "prepare",
        "atlas",
        "clocks",
        "robustness transfer batch filtered",
        "pathways",
        "ontology",
        "go_panels",
        "regional_expression",
        "maps",
        "panels",
        "neighbors aging_coronal exercise reprogramming aging_sagittal",
        "proximity",
        "expression",
        "controls",
        "additional",
        "variations",
        "figure_checks",
        "graph",
        "graph --retain-zeros",
    ):
        execute(*task.split())
    subprocess.run(["Rscript", "validate_go.R"], cwd=subdir, check=True)
    execute("remaining_panels")
    execute("study_checks", external)
    execute("allen_regional", reference, base=here)
    for task in ("zeng", "kukanja", "ximerakis"):
        execute(task, external, base=here)
    execute("paper_audit", base=here)
    subprocess.run(
        [sys.executable, "-B", "-m", "unittest", "discover", "-s", here, "-v"], check=True
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("folder", "reference", "external"):
        p.add_argument(name, type=Path)
    p.add_argument("--download", action="store_true", help="Fetch missing study inputs with curl")
    p.add_argument(
        "--check-only",
        action="store_true",
        help="Validate input manifests without rerunning analyses",
    )
    run(**vars(p.parse_args()))
