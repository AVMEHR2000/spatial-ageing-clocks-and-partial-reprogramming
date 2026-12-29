"""Compare plotted positions and approximate colours against the pinned article PDF."""

import argparse
import hashlib
from pathlib import Path

import numpy as np
import pymupdf
from check import read, write

PDF_SHA256 = "347ce37a37d83ce00919c038b6e6b66c1fb834569a9364051454d16d0d71c48a"
TYPES = [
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


def pixels(page, rect, scale):
    pix = page.get_pixmap(
        matrix=pymupdf.Matrix(scale, scale), clip=pymupdf.Rect(*rect), alpha=False
    )
    return (
        np.frombuffer(pix.samples, dtype=np.uint8).reshape(pix.height, pix.width, 3).astype(float)
    )


def nearest_colour(scale, rgb):
    squared = np.sum((scale - rgb) ** 2, axis=1)
    return np.mean(np.flatnonzero(squared == squared.min()))


def read_dots(page):
    # The PDF embeds this panel as a bitmap. The ticks at 0.95 and 0.60
    # are 252 pixels apart at 3x magnification. Dot size encodes a different metric.
    image = pixels(page, (35, 47, 300, 215), 3)
    bar = np.median(image[54:313, 707:713], axis=1)
    for k in range(5, 41, 5):
        for j, ct in enumerate(TYPES):
            x = round(236.5 + j * 32.47)
            y = round(297 - (k / 5 - 1) * 32.5)
            colour = np.median(image[y - 1 : y + 2, x - 1 : x + 2], axis=(0, 1))
            index = 54 + nearest_colour(bar, colour)
            yield (ct, k), 0.95 - (index - 56) / 720


def read_tiles(page):
    # The published panels have separate colour scales. Measure each one
    # from its own labelled ticks. A small grey vector X denotes a missing value.
    regions = ["CTX", "STR", "CC/ACO", "VEN"]
    shapes = page.get_drawings()
    for panel, left, rows, bar_x, points_per_month in [
        ("3f", 355.10, 14, 386, 4.642),
        ("3g", 504.76, 13, 538, 11.88),
    ]:
        side = 84.94 / rows
        bar = pixels(page, (bar_x - 1, 210, bar_x + 1, 295), 8)
        scale = np.median(bar, axis=1)
        tiles = {}
        for shape in shapes:
            box = shape["rect"]
            if not shape["fill"] or not (
                left - 0.04 <= box.x0 < left + 4 * side and 210.1 <= box.y0 < 295
            ):
                continue
            if abs(box.width - side) < 0.03 and abs(box.height - side) < 0.03:
                value = np.round(255 * np.array(shape["fill"])), scale, points_per_month
            elif len(shape["items"]) == 16 and abs(box.width - 3.37) < 0.04:
                value = None
            else:
                continue
            i = int(((box.y0 + box.y1) / 2 - 210.21) / side)
            j = int(((box.x0 + box.x1) / 2 - left) / side)
            key = panel, TYPES[i], regions[j]
            if key in tiles:
                raise ValueError(f"Duplicate tile {key}")
            tiles[key] = value
        if len(tiles) != 4 * rows:
            raise ValueError(f"Unexpected layout in Figure {panel}")
        yield from tiles.items()


def regional_dots(page, global_rows, summary):
    # Settings are (crop, x and step for the 14 targets, y and step for settings,
    # colour bar x, crop rows delimiting the colour bar, reference r and row, pixels per r).
    panels = [
        (
            "ED5h",
            (237, 475, 470, 580),
            221.4,
            38.09,
            64.4,
            42.15,
            775,
            45,
            337,
            0,
            190.6,
            147.85,
            ["CTX_L1/MEN", "CTX_L2/3", "CTX_L4/5/6", "STR_CP/ACB", "STR_LS/NDB", "CC/ACO", "VEN"],
        ),
        (
            "ED5i",
            (50, 611, 545, 691),
            143.6,
            51.90,
            83.5,
            52.3,
            864,
            59,
            160,
            0.75,
            87.3,
            154.6,
            ["global_r", "on_r"],
        ),
        (
            "ED5j",
            (50, 611, 545, 691),
            1158.2,
            52.13,
            83.2,
            52.1,
            1875,
            59,
            160,
            0.75,
            79.3,
            169.8,
            ["on_r", "off_r"],
        ),
    ]
    for panel, rect, x, dx, y, dy, bx, top, end, anchor, origin, units, settings in panels:
        image = pixels(page, rect, 4)
        scale = np.median(image[top:end, bx - 1 : bx + 2], axis=1)
        for i, setting in enumerate(settings):
            for j, ct in enumerate(TYPES):
                value = global_rows[(ct, setting)] if panel == "ED5h" else summary[ct][setting]
                if not value:
                    continue
                cx, cy = round(x + dx * j), round(y + dy * i)
                colour = np.median(image[cy - 1 : cy + 2, cx - 1 : cx + 2], axis=(0, 1))
                approx = anchor - (top + nearest_colour(scale, colour) - origin) / units
                yield panel, ct, setting, float(value), approx


def regional_check(doc, out):
    global_rows = {(r["cell_type"], r["subregion"]): r["r"] for r in read(out, "global_regions")}
    summary = {r["cell_type"]: r for r in read(out, "regional_summary")}
    rows = []
    for panel, ct, setting, value, approx in regional_dots(doc[29], global_rows, summary):
        zero = None
        if setting == "on_r" and int(summary[ct]["unscored_cells"]):
            zero = float(summary[ct]["zero_diagnostic_r"])
        rows.append(
            {
                "panel": panel,
                "cell_type": ct,
                "setting": setting,
                "computed_r": value,
                "approx_r_from_colour": approx,
                "abs_difference": abs(value - approx),
                "zero_diagnostic_r": zero,
                "abs_zero_diagnostic_difference": None if zero is None else abs(zero - approx),
            }
        )
    write(out / "regional_panel_checks.csv", rows)
    for panel in ["ED5h", "ED5i", "ED5j"]:
        part = [r for r in rows if r["panel"] == panel]
        print(
            panel,
            len(part),
            "correlations, largest colour discrepancy",
            max(r["abs_difference"] for r in part),
        )


def compare(doc, out):
    reference = dict(read_dots(doc[29]))
    tiles = dict(read_tiles(doc[5]))
    results = []
    for row in read(out, "sensitivity"):
        r = reference.pop((row["cell_type"], int(row["neighbours"])))
        results.append(
            {
                "panel": "ED5a",
                "cell_type": row["cell_type"],
                "setting": row["neighbours"],
                "quantity": "correlation",
                "calculated": row["r"],
                "r_from_colour": r,
                "abs_r_difference": abs(float(row["r"]) - r),
                "max_rgb_difference": None,
                "tile": None,
            }
        )
    for row in read(out, "intervention_regions"):
        tile = tiles.pop((row["panel"], row["cell_type"], row["region"]))
        if (tile is None) != (row["months"] == ""):
            raise ValueError(f"Mask differs for {row}")
        discrepancy = None
        if tile is not None:
            # Several values close to zero share a colour. Compare in RGB space
            # instead of trying to infer a unique numerical value from a tile.
            colour, scale, points_per_month = tile
            y = 252.68 - float(row["months"]) * points_per_month
            if not 209.9 <= y <= 295.5:
                raise ValueError("Estimate outside the published colour bar")
            index = int(np.clip((y - 210) * 8, 0, len(scale) - 1))
            discrepancy = int(np.max(np.abs(colour - scale[index])))
        results.append(
            {
                "panel": row["panel"],
                "cell_type": row["cell_type"],
                "setting": row["region"],
                "quantity": "months",
                "calculated": row["months"],
                "r_from_colour": None,
                "abs_r_difference": None,
                "max_rgb_difference": discrepancy,
                "tile": "excluded" if tile is None else "shown",
            }
        )
    if reference or tiles:
        raise ValueError("Incomplete panel coverage")
    write(out / "panel_checks.csv", results)
    for panel in ["ED5a", "3f", "3g"]:
        key = "abs_r_difference" if panel == "ED5a" else "max_rgb_difference"
        diff = [r[key] for r in results if r["panel"] == panel and r[key] is not None]
        print(panel, len(diff), key, max(diff))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("article", type=Path)
    parser.add_argument("--output", type=Path, default=Path(__file__).resolve().parent / "results")
    args = parser.parse_args()
    with args.article.open("rb") as f:
        if hashlib.file_digest(f, "sha256").hexdigest() != PDF_SHA256:
            raise ValueError("This colour comparison requires the PDF layout linked in the README")
    with pymupdf.open(args.article) as doc:
        compare(doc, args.output)
        regional_check(doc, args.output)
