"""Display pairwise associations and the spatial permutations on a common row order."""

import numpy as np
from check import read
from figures import blue, done, grey, plt, red
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D


def draw(out):
    rows = read(out, "proximity")
    summary = sorted(read(out, "proximity_summary"), key=lambda r: -float(r["mean_effect"]))
    names = [r["effector"] for r in summary]
    targets = list(dict.fromkeys(r["target"] for r in rows))
    effects = {(r["effector"], r["target"]): float(r["effect"] or "nan") for r in rows}
    matrix = np.array([[effects[name, t] for t in targets] for name in names])
    magnitude = np.nanquantile(np.abs(matrix), 0.98)
    palette = LinearSegmentedColormap.from_list("age", ["#11618a", "#f6f7f3", "#b24123"])
    palette.set_bad("#edefed")
    fig, (a, b) = plt.subplots(
        1, 2, figsize=(11.6, 9.1), sharey=True, gridspec_kw={"width_ratios": [1.25, 1]}
    )
    fig.subplots_adjust(left=0.16, right=0.97, top=0.86, bottom=0.25, wspace=0.15)
    fig.text(0.16, 0.96, "Predicted age near different cell types", fontsize=17, weight="bold")
    fig.text(
        0.16,
        0.921,
        "Coronal sections from 20 mice   /   Near minus far in pooled standard deviation units",
        fontsize=11,
    )
    a.set_title("A    By target cell type", fontsize=12)
    b.set_title("B    Mean across eligible targets", fontsize=12)
    img = a.imshow(matrix, cmap=palette, aspect="auto", vmin=-magnitude, vmax=magnitude)
    a.set_xticks(
        np.arange(len(targets)),
        targets,
        rotation=55,
        ha="right",
        rotation_mode="anchor",
        fontsize=9,
    )
    a.set_yticks(np.arange(len(names)), names, fontsize=9.5)
    a.set_ylabel("Nearby cell type", labelpad=9)
    a.set_xticks(np.arange(0.5, len(targets) - 1), minor=True)
    a.set_yticks(np.arange(0.5, len(names) - 1), minor=True)
    a.tick_params(which="both", length=0)
    a.grid(which="minor", color="white", lw=1)
    a.spines["bottom"].set_visible(False)
    for i, j in np.argwhere(~np.isfinite(matrix)):
        a.text(j, i, "×", ha="center", va="center", color="#788282", fontsize=10)
    for label in a.get_yticklabels() + a.get_xticklabels():
        if label.get_text() in ("NSC", "Neuroblast", "T cell"):
            label.set_weight("bold")
    cax = fig.add_axes([0.16, 0.074, 0.37, 0.013])
    cb = fig.colorbar(
        img,
        cax=cax,
        orientation="horizontal",
        extend="both",
        ticks=[-0.8 * magnitude, 0, 0.8 * magnitude],
        format="%.2f",
    )
    cb.outline.set_visible(False)
    cax.tick_params(labelsize=9)
    cax.set_title(
        "Lower predicted age                     Higher predicted age",
        fontsize=9,
        weight="normal",
        pad=6,
    )
    b.axvline(0, color="#66818e", lw=1, ls="--")
    b.set_xlim(-0.385, 0.385)
    b.set_xticks(np.arange(-3, 4) * 0.1)
    b.tick_params(axis="x", labelsize=9)
    b.set_axisbelow(True)
    b.grid(axis="x", color="#e8ecec")
    for i, r in enumerate(summary):
        v = float(r["mean_effect"])
        m = float(r["permuted_median"])
        if r["effector"] in ("NSC", "Neuroblast", "T cell"):
            b.axhspan(i - 0.47, i + 0.47, color="#f1f5f4", zorder=-1)
        b.plot([float(r["permuted_low"]), float(r["permuted_high"])], [i, i], color=grey, lw=2)
        b.plot(m, i, "s", ms=4.5, mfc="white", mec=grey)
        b.plot(v, i, "o", ms=6, color=red if v > 0 else blue)
        if r["effector"] in ("NSC", "Neuroblast", "T cell"):
            b.annotate(
                f"{v:+.3f}",
                (v, i),
                xytext=(8 if v < -0.25 else -8, 0),
                textcoords="offset points",
                va="center",
                ha="left" if v < -0.25 else "right",
                fontsize=9,
                weight="bold",
            )
    b.legend(
        handles=[
            Line2D(
                [],
                [],
                marker="o",
                color=blue,
                linestyle="none",
                label="Lower mean near the indicated cell type",
            ),
            Line2D(
                [],
                [],
                marker="o",
                color=red,
                linestyle="none",
                label="Higher mean near the indicated cell type",
            ),
            Line2D(
                [],
                [],
                marker="s",
                color=grey,
                mfc="white",
                label="Median and central 95% of 20 spatial shuffles",
            ),
        ],
        frameon=False,
        loc="upper left",
        bbox_to_anchor=(-0.03, -0.06),
        fontsize=9.5,
    )
    fig.text(0.62, 0.098, "×   Effect omitted when either group has 50 cells or fewer.", fontsize=9)
    fig.text(
        0.62, 0.064, "Colours saturate at the 98th percentile of absolute effects.", fontsize=9
    )
    done(fig, out, "proximity")
