"""Visualize grouping sensitivity in the combined Allen cohorts."""

import argparse
from pathlib import Path

from check import read
from figures import blue, done, grey, plt, red
from matplotlib.lines import Line2D

NAMES = {
    "Astrocyte": "Astrocytes",
    "Endothelial": "Endothelial cells",
    "Microglia": "Microglia",
    "Neuron-Excitatory": "Excitatory neurons",
    "Neuron-MSN": "Medium spiny neurons",
    "Oligodendrocyte": "Oligodendrocytes",
    "Pericyte": "Pericytes",
}


def key(row):
    return tuple(row[k] for k in ("prediction", "centering", "matching"))


def draw(out):
    def combined(table):
        return [
            r
            for r in read(out, "allen_proximity_" + table)
            if r["scope"] == "all" and r["effector"] == "T cell"
        ]

    pairs = {(key(r), r["target"]): float(r["effect"]) for r in combined("pairs") if r["effect"]}
    means = {key(r): float(r["mean_effect"]) for r in combined("means")}
    a, b = "shared", "separate"
    start, end = (a, a, a), (b, b, b)
    order = sorted(NAMES, key=lambda t: pairs[start, t])
    fig, (left, right) = plt.subplots(
        1, 2, figsize=(11.6, 4.7), gridspec_kw={"width_ratios": [1.25, 1], "wspace": 0.65}
    )
    fig.subplots_adjust(bottom=0.22, top=0.75)
    for ax in [left, right]:
        ax.set_axisbelow(True)
        ax.grid(axis="x", color="#e2e9ea", linewidth=0.75)
        ax.tick_params(labelsize=9)
    left.set_title("A    Cells near T cells versus far away", fontsize=11)
    left.axvline(0, color=grey, lw=1)
    for y, t in enumerate(order):
        x1, x2 = pairs[start, t], pairs[end, t]
        left.plot([x1, x2], [y - 0.10, y + 0.10], color=grey, lw=1.5)
        left.scatter(x1, y - 0.10, marker="o", s=33, color=red, zorder=3)
        left.scatter(x2, y + 0.10, marker="D", s=27, color=blue, zorder=3)
    left.set(
        yticks=range(len(order)),
        yticklabels=[NAMES[t] for t in order],
        ylim=(-0.6, 6.6),
        xlim=(-1.05, 1.15),
        xticks=[-1, -0.5, 0, 0.5, 1],
    )
    left.set_xlabel("Near minus far (pooled SD)", labelpad=9)
    left.legend(
        handles=[
            Line2D([], [], marker=m, ls="", color=c, label=l)
            for m, c, l in [("o", red, "Shared labels"), ("D", blue, "Separate cohorts")]
        ],
        ncol=2,
        loc="lower center",
        bbox_to_anchor=(0.50, -0.465),
        frameon=False,
        fontsize=9,
        handletextpad=0.25,
    )
    right.set_title("B    Which step changes the mean?", fontsize=11)
    stages = [
        ("All three steps", end),
        ("Near/far selection only", (a, a, b)),
        ("Centering only", (a, b, a)),
        ("Age prediction only", (b, a, a)),
        ("Shared labels", start),
    ]
    right.axvline(means[start], color=red, ls="--", lw=1, alpha=0.7)
    for y, (_, k) in enumerate(stages):
        val = means[k]
        color = red if k == start else blue if k == end else "#426274"
        right.plot([means[start], val], [y, y], color=color, lw=1.7)
        right.scatter(val, y, color=color, s=36, marker="D" if k == end else "o", zorder=3)
        right.annotate(
            f"{val:.4f}",
            (val, y),
            xytext=(14 if val < means[start] else 8, 0),
            textcoords="offset points",
            va="center",
            color=color,
            fontsize=9,
        )
    right.set(
        yticks=range(len(stages)),
        yticklabels=[label for label, _ in stages],
        ylim=(-0.45, 4.45),
        xlim=(0.226, 0.263),
        xticks=[0.23, 0.24, 0.25, 0.26],
    )
    right.set_xlabel("Mean across seven target types (pooled SD)", labelpad=9)
    right.text(
        0.5,
        -0.4,
        "Rows show where the cohorts were separated.",
        transform=right.transAxes,
        ha="center",
        fontsize=9,
        color="#456475",
    )
    fig.text(0.125, 0.96, "T-cell proximity in the Allen spatial data", fontsize=16, weight="bold")
    fig.text(
        0.125,
        0.875,
        "Control and LPS sections combined. Positive values indicate higher relative predicted age near T cells.",
        fontsize=10,
    )
    done(fig, out, "allen_proximity")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    draw(parser.parse_args().output)
