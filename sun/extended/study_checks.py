"""Check the filtering ledger, final distributions and available injury metadata."""

import tarfile
import io
from collections import Counter
import gzip
import csv
from scipy.stats import mannwhitneyu
from common import OUT
from common import np, h5py, table, save, files, datafile, sys, Path, field


def samples():
    rows = []
    stages = []
    for key, *ref in table(2)[1:]:
        assert key in files
        with h5py.File(datafile(key)) as f:
            observed, code = field(f, "celltype")
            observed = set(observed[np.unique(code)])
            defined = {v[0] for v in table(5, key)[1:]}
            for attr, val in zip(("volume", "transcript_count", "num_detected_genes"), ref):
                mean = float(f["obs"][attr][:].astype(float).mean())
                rows.append(
                    dict(
                        dataset=key,
                        field=attr,
                        final_mean=mean,
                        reported=val,
                        difference=mean - val,
                        only_observed="|".join(sorted(observed - defined)),
                        only_in_table="|".join(sorted(defined - observed)),
                    )
                )
    for key, mouse, slide, group, age, *counts in table(3, 1)[1:]:
        stages.append(
            dict(
                dataset=key,
                mouse=mouse,
                initial=counts[0],
                after_doublet=counts[1],
                after_volume=counts[2],
                after_extreme=counts[3],
                final=counts[4],
                monotone=all(a >= b for a, b in zip(counts, counts[1:])),
            )
        )
    save("filtered_qc", rows)
    save("filter_steps", stages)


def index(file):
    with gzip.open(file, "rt", encoding="utf-8-sig") as f:
        names = f.readline().strip().split(",")[1:]
        ids = [line.partition(",")[0] for line in f if line.strip()]
        assert len(set(ids)) == len(ids)
        return names, set(ids)


def injury(folder):
    panel = {v[1] for v in table(1)[1:]}
    rows = []
    for path in sorted(folder.glob("GSM61259*_cell_by_gene.csv.gz")):
        fields, cells = index(path)
        coords, metadata = index(path.with_name(path.name.replace("by_gene", "metadata")))
        rows.append(
            dict(
                sample=path.name.split("_")[0],
                cells=len(cells),
                same_ids=cells == metadata,
                columns=len(fields),
                shared_genes=len(panel.intersection(fields)),
                metadata="|".join(coords),
            )
        )
    save("injury_inputs", rows)


def proportions():
    # Nominal two-sided annotations transcribed from Extended Data Fig. 7c,d.
    rows = []
    for key, control, young, treated, young_hits, treated_hits in [
        (
            "exercise",
            "old_control",
            "young_control",
            "old_exercise",
            {"NSC", "Neuroblast", "Oligodendrocyte"},
            set(),
        ),
        (
            "reprogramming",
            "old_notreatment",
            "young_notreatment",
            "old_treatment",
            {"Endothelial", "Microglia", "NSC", "Oligodendrocyte"},
            {"Pericyte"},
        ),
    ]:
        with (OUT / (key + "_fractions.csv")).open() as f:
            data = list(csv.DictReader(f))
        for ct in sorted({v["cell_type"] for v in data}):
            for other, hits in [(young, young_hits), (treated, treated_hits)]:
                x, y = (
                    [
                        float(v["fraction"])
                        for v in data
                        if v["cell_type"] == ct and v["cohort"] == arm
                    ]
                    for arm in (control, other)
                )
                assert len(x) == len(y) == 4
                u, p = mannwhitneyu(x, y, alternative="two-sided")
                printed = "0.029" if ct in hits else "NS"
                rows.append(
                    dict(
                        dataset=key,
                        cell_type=ct,
                        first=control,
                        second=other,
                        median_first=np.median(x),
                        median_second=np.median(y),
                        u=u,
                        p=p,
                        printed=printed,
                        agreement=(round(p, 3) == 0.029 if ct in hits else p > 0.05),
                    )
                )
    save("intervention_composition", rows)


def pilot_archive(path):
    # This is a separate TISSUE release, not evidence for the six-section contrasts.
    rows = []
    with tarfile.open(path, "r|gz") as archive:
        for item in archive:
            if not (
                item.name.startswith("DataUploadFinal/SVZ") and item.name.endswith("/Metadata.txt")
            ):
                continue
            with io.StringIO(archive.extractfile(item).read().decode("utf-8")) as file:
                sizes = Counter((v["age"], v["sample"]) for v in csv.DictReader(file))
            for (age, sample), n in sorted(sizes.items()):
                rows.append(dict(folder=item.name.split("/")[1], age=age, sample=sample, cells=n))
    save("pilot_archive", rows)


if __name__ == "__main__":
    proportions()
    samples()
    injury(Path(sys.argv[2]))
    pilot_archive(Path(sys.argv[2]) / "DataUploadFinal.tar.gz")
