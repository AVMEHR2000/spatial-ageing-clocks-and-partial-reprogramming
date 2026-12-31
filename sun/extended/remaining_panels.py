"""Transcripts in T cells, published UMAP coordinates by arm, and clock coefficients."""

import csv
from common import OUT, np, datafile, matrix, blocks, meta, save, table, h5py
from maps import plt, Line2D


def subtypes():
    key = "aging_coronal"
    d = meta(key)
    genes = list(d["genes"])
    c = list(d["celltype_levels"]).index("T cell")
    x = np.concatenate([np.load(matrix(key, j, c, "raw")) for j, _ in blocks(d)])
    e, g, cd8, cd4, fox = (
        x[:, genes.index(m)] > 0 for m in ("Cd3e", "Cd3g", "Cd8a", "Cd4", "Foxp3")
    )
    save(
        "t_cell_markers",
        [
            dict(markers=label, positive=int(q.sum()), total=len(x), fraction=q.mean())
            for label, q in zip(
                ("Cd3e or Cd3g", "Cd8a+ Cd4-", "Cd8a- Cd4+", "Cd8a- Cd4+ Foxp3+"),
                (e | g, cd8 & ~cd4, ~cd8 & cd4, ~cd8 & cd4 & fox),
            )
        ],
    )


def conditions():
    fig, axes = plt.subplots(1, 2, figsize=(11, 6), layout="constrained")
    colors = np.array([[0.33, 0.25, 0.56], [0.92, 0.59, 0.10], [0.04, 0.47, 0.38]])
    for ax, key, labels, title in zip(
        axes,
        ("exercise", "reprogramming"),
        (
            ("young_control", "old_control", "old_exercise"),
            ("young_notreatment", "old_notreatment", "old_treatment"),
        ),
        ("Exercise", "Partial reprogramming"),
    ):
        d = meta(key)
        with h5py.File(datafile(key)) as f:
            xy = f["obsm/X_umap"][:]
        ids = d["cohort_levels"][d["cohort"]]
        assert set(ids) == set(labels)
        bins = np.floor((xy - xy.min(0)) / np.ptp(xy, axis=0) * 699).astype(int)
        points = bins[:, 0] + 700 * bins[:, 1]
        counts = np.stack([np.bincount(points[ids == v], minlength=700**2) for v in labels], axis=1)
        n = counts.sum(axis=1)
        image = (counts @ colors + (n == 0)[:, None]) / np.maximum(n[:, None], 1)
        ax.imshow(image.reshape(700, 700, 3), origin="lower")
        ax.set_title(title, loc="left", fontweight="bold")
        ax.axis("off")
        legend = [
            "Young control",
            "Old control",
            "Old exercise" if key == "exercise" else "Old OSKM",
        ]
        ax.legend(
            handles=[
                Line2D([], [], marker="o", color=color, lw=0, label=name)
                for color, name in zip(colors, legend)
            ],
            loc="upper center",
            bbox_to_anchor=(0.5, -0.01),
            ncol=3,
            frameon=False,
        )
    fig.savefig(OUT / "conditions.png", dpi=165)
    plt.close(fig)


def coefficients():
    with (OUT.parent.parent / "results/coefficients.csv").open() as f:
        rows = sorted(csv.DictReader(f), key=lambda v: v["gene"].lower())
    names = table(10)[0][1:]
    values = np.array([[float(v[ct]) for v in rows] for ct in names])
    bound = np.max(abs(values))
    fig, axes = plt.subplots(3, 1, figsize=(18, 11), layout="constrained")
    for j, ax in enumerate(axes):
        ix = slice(j * 100, (j + 1) * 100)
        im = ax.imshow(
            values[:, ix],
            vmin=-bound,
            vmax=bound,
            cmap="RdBu_r",
            aspect="auto",
            interpolation="nearest",
        )
        ax.set_xticks(range(100), [v["gene"] for v in rows[ix]], fontsize=7, rotation=90)
        ax.set_yticks(range(len(names)), names, fontsize=8)
        ax.tick_params(length=1)
    fig.colorbar(im, ax=axes, shrink=0.55, label="Standardized coefficient")
    fig.suptitle(
        "Spatial ageing clocks fitted to all 20 coronal mice", fontweight="bold", fontsize=16
    )
    fig.savefig(OUT / "coefficient_heatmap.png", dpi=155)
    plt.close(fig)


if __name__ == "__main__":
    subtypes()
    conditions()
    coefficients()
