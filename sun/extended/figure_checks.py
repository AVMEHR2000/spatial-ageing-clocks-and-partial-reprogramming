"""Optional comparison to raster colours in the open-access PDF and S1 labels.

Usage: python figure_checks.py DATA_FOLDER. Requires PyMuPDF.
The coordinates below refer only to the pinned PDF layouts.
"""

import hashlib
import pymupdf
from common import np, ROOT, OUT, save
from pathways import read


def document(name, sha):
    path = ROOT / name
    with path.open("rb") as f:
        assert hashlib.file_digest(f, "sha256").hexdigest() == sha
    return pymupdf.open(path)


def render(doc, page, box, scale):
    pix = doc[page - 1].get_pixmap(
        matrix=pymupdf.Matrix(scale, scale), clip=pymupdf.Rect(*box), alpha=False
    )
    return (
        np.frombuffer(pix.samples, dtype=np.uint8).reshape(pix.height, pix.width, 3).astype(float)
    )


def compare():
    paper = document(
        "article.pdf", "347ce37a37d83ce00919c038b6e6b66c1fb834569a9364051454d16d0d71c48a"
    )
    sup = document("supp.pdf", "4d89d431608a98d79bb476a9dd48c6d689fc9d801ad1828a1ac7a3a13fcf6dad")
    types = [
        "Neuron-Excitatory",
        "Neuron-MSN",
        "Astrocyte",
        "Microglia",
        "Oligodendrocyte",
        "OPC",
        "Endothelial",
        "Pericyte",
        "VSMC",
        "Ependymal",
        "Neuroblast",
        "NSC",
        "Macrophage",
        "T cell",
    ]
    terms = read("go_panel_terms")
    lines = sup[1].get_text().splitlines()
    labels = []
    for name, i in zip(["go_s1b", "go_s1a"], [j for j, v in enumerate(lines) if v == "Cell Type"]):
        pub = lines[i + 1 : lines.index("GO Biological Process", i)]
        calc = [r["term"] for r in terms if r["figure"] == name]
        assert len(pub) == len(calc)
        labels.append(
            dict(
                figure=name,
                metric="ordered labels",
                matched=sum(x == y for x, y in zip(pub, calc)),
                total=len(pub),
            )
        )
    image4 = render(paper, 29, (15, 0, 580, 560), 2.4)
    image5 = render(paper, 30, (15, 240, 580, 455), 2.4)
    for name, x0, x1, y0, y1 in [
        ("go_ed4c", 464, 628, 650, 1057),
        ("go_ed5e", 433, 574, 123, 473),
        ("go_ed5f", 1022, 1163, 123, 473),
    ]:
        region = name == "go_ed4c"
        image = image4 if region else image5
        plotted = [r["term"] for r in terms if r["figure"] == name]
        sheets = (
            [
                "Increasing Late",
                "Increasing Gradual",
                "Midlife Trough",
                "Early Peak",
                "Midlife Peak",
                "Late Peak",
                "Midlife Decrease",
                "Decreasing Early",
                "Decreasing Gradual",
            ]
            if region
            else [t + ("_increasing" if name.endswith("e") else "_decreasing") for t in types]
        )
        known = {(r["sheet"], r["term"]) for r in read("go_table9" if region else "go_table11")}
        ok = 0
        for i, term in enumerate(plotted):
            y = int(y0 + (y1 - y0) * (i + 0.5) / len(plotted))
            for j, sheet in enumerate(sheets):
                x = int(x0 + (x1 - x0) * (j + 0.5) / len(sheets))
                dark = np.min(np.median(image[y - 1 : y + 2, x - 1 : x + 2], axis=(0, 1))) < 230
                ok += int(dark == ((sheet, term) in known))
        labels.append(
            dict(
                figure=name,
                metric="filled or white tile",
                matched=ok,
                total=len(sheets) * len(plotted),
            )
        )
    save("go_image_checks", labels)
    print(labels)
    im = render(paper, 30, (35, 47, 300, 215), 3)
    # Tick 0.95 at row 56 and 0.60 at row 308, spaced by 36 pixels per 0.05.
    bar = np.median(im[54:313, 707:713], axis=1)
    summary = []
    for k in range(5, 41, 5):
        import csv

        with (OUT.parent.parent / "results/sensitivity.csv").open() as f:
            results = {
                r["cell_type"]: float(r["r"])
                for r in csv.DictReader(f)
                if int(r["neighbours"]) == k
            }
        assert set(types) == set(results)
        for j, t in enumerate(types):
            x = round(236.5 + j * 32.47)
            y = round(297 - (k / 5 - 1) * 32.5)
            color = np.median(im[y - 1 : y + 2, x - 1 : x + 2], axis=(0, 1))
            delta = np.sum((bar - color) ** 2, axis=1)
            position = 54 + np.mean(np.flatnonzero(delta == delta.min()))
            approx = 0.95 - (position - 56) / 720
            summary.append(
                dict(
                    neighbours=k,
                    cell_type=t,
                    calculated_r=results[t],
                    estimated_from_colour=approx,
                    abs_difference=abs(approx - results[t]),
                )
            )
    save("ed5a_colour_check", summary)
    print(len(summary), "dots, maximum discrepancy", max(r["abs_difference"] for r in summary))


if __name__ == "__main__":
    compare()
