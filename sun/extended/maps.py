"""Redraw released UMAP coordinates and whole sections. No clustering is inferred."""

from common import np, h5py, meta, level, blocks, datafile, OUT
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D


PALETTE = [
    "#31765f",
    "#91ba65",
    "#a48916",
    "#527dbe",
    "#38a8ae",
    "#8cc3e1",
    "#006da1",
    "#b04737",
    "#8e383e",
    "#ee795e",
    "#ce8673",
    "#5b6270",
    "#ff9e1d",
    "#a05412",
    "#602367",
    "#97639f",
    "#c43185",
    "#cc9dc6",
    "#d2d6d9",
]


def main():
    types = list(meta("aging_coronal")["celltype_levels"]) + ["Unknown"]
    colors = np.array(matplotlib.colors.to_rgba_array(PALETTE))
    fig, ax = plt.subplots(4, 2, figsize=(10, 13))
    fig.subplots_adjust(hspace=0.39, wspace=0.07, top=0.93, bottom=0.15)
    for i, (k, title) in enumerate(
        [
            ("aging_coronal", "Coronal ageing"),
            ("aging_sagittal", "Sagittal ageing"),
            ("exercise", "Exercise"),
            ("reprogramming", "Partial reprogramming"),
        ]
    ):
        d = meta(k)
        with h5py.File(datafile(k)) as f:
            umap = f["obsm/X_umap"][:]
        ids = np.array([types.index(t) for t in d["celltype_levels"]])[d["celltype"]]
        j, s = next(blocks(d))
        examples = [
            (umap, ids, f"{title}   ·   {len(ids):,} cells"),
            (
                d["xy"][s],
                ids[s],
                f"Mouse {level(d, 'mouse_id', s.start)}   ·   {d['age'][s.start]:g} months",
            ),
        ]
        for column, (a, (xy, c, label)) in enumerate(zip(ax[i], examples)):
            order = np.random.default_rng(42).permutation(len(c))
            # Render as an RGB histogram so all cells contribute without overplotting order.
            x, y = xy[order].T
            u = np.ptp(x)
            v = np.ptp(y)
            w = 490 if column else 600
            h = max(1, int(w * v / u))
            ix = np.clip(((x - x.min()) / u * (w - 1)).astype(int), 0, w - 1)
            iy = np.clip(((y - y.min()) / v * (h - 1)).astype(int), 0, h - 1)
            loc = iy * w + ix
            counts = np.bincount(loc, minlength=w * h)
            rgb = np.stack(
                [
                    np.bincount(loc, weights=colors[c[order], ch], minlength=w * h)
                    for ch in range(3)
                ],
                axis=1,
            )
            rgb = (rgb + (counts == 0)[:, None]) / np.maximum(counts[:, None], 1)
            a.imshow(rgb.reshape(h, w, 3).clip(0, 1), origin="lower", interpolation="nearest")
            a.set_title(label, fontsize=10, color="#153b4d", loc="left")
            a.set_axis_off()
    fig.suptitle(
        "Published UMAP coordinates and example sections",
        fontsize=17,
        fontweight="bold",
        y=0.98,
        color="#173447",
    )
    handles = [
        Line2D([], [], marker="o", color=color, lw=0, label=t, markersize=7)
        for t, color in zip(types, PALETTE)
    ]
    fig.legend(
        handles=handles,
        ncols=4,
        frameon=False,
        loc="lower center",
        bbox_to_anchor=(0.5, 0.025),
        fontsize=9,
    )
    fig.savefig(OUT / "maps.png", dpi=150, bbox_inches="tight", pad_inches=0.18)


if __name__ == "__main__":
    main()
