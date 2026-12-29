"""Compare predictions from the original and restricted panels in the same mice."""

import argparse
from pathlib import Path

from check import index, read
from figures import blue, done, grey, plt, red
from matplotlib.lines import Line2D

COLOURS = (blue, red)


def draw(baseline, results):
    contrasts = [
        index(read(d, name), "comparison", "cell_type")
        for d, name in [(baseline, "contrasts"), (results, "filtered_contrasts")]
    ]
    means = index(read(results, "filtered_summary"), "effector")
    pairs = [
        index(read(d, name), "effector", "target")
        for d, name in [(baseline, "proximity"), (results, "filtered_proximity")]
    ]
    fig, (left, right) = plt.subplots(1, 2, figsize=(11.4, 4.7))
    fig.subplots_adjust(left=0.11, right=0.98, wspace=0.66, bottom=0.21, top=0.73)
    fig.text(
        0.01,
        0.935,
        "How much do the estimates change when 80 genes are removed?",
        fontsize=16,
        weight="bold",
    )
    fig.legend(
        handles=[
            Line2D([], [], color=c, marker="o", lw=0, markersize=7, label=t)
            for c, t in zip(COLOURS, ["300 genes", "220 genes"])
        ],
        loc="upper left",
        bbox_to_anchor=(0, 0.916),
        ncol=2,
        frameon=False,
        handletextpad=0.25,
        columnspacing=1.5,
    )
    for ax in (left, right):
        ax.axvline(0, color=grey, lw=1, ls="--", zorder=0)
        ax.tick_params(axis="y", pad=7)
        ax.grid(axis="x", color="#e8eef0", lw=0.7)
        ax.set_axisbelow(True)
    left.set_title("A    Partial reprogramming", fontsize=12)
    types = ("NSC", "Neuroblast")
    for pos, name in enumerate(types):
        for i, col in enumerate(COLOURS):
            row = contrasts[i]["Old OSKM vs Old Control", name]
            m, lo, hi = (float(row[k]) for k in ("months", "paper_low", "paper_high"))
            y = 1 - pos + (0.13 if i == 0 else -0.13)
            left.hlines(y, lo, hi, lw=2, color=col)
            left.plot(m, y, "o", ms=7, color=col)
            left.text(
                m,
                y + (0.10 if i == 0 else -0.16),
                f"{m:.2f}",
                color=col,
                ha="center",
                va="center",
                fontsize=10,
                weight="bold",
            )
    left.set(
        yticks=[1, 0], yticklabels=types, ylim=(-0.5, 1.5), xlim=(-8, 8), xticks=[-8, -4, 0, 4, 8]
    )
    left.set_xlabel("Median predicted age, OSKM minus control (months)", labelpad=9, fontsize=10)
    right.set_title("B    Cell proximity", fontsize=12)
    labels = [
        "Near NSC\n9 target types",
        "Near neuroblast\n11 target types",
        "Neuroblasts\nnear NSCs",
        "NSCs near\nneuroblasts",
    ]
    right.axhline(1.5, color="#cbd7d9", lw=1)
    for pos, (source, target) in enumerate(
        [("NSC", None), ("Neuroblast", None), ("NSC", "Neuroblast"), ("Neuroblast", "NSC")]
    ):
        for i, col in enumerate(COLOURS):
            x = float(
                means[source,][("mean_300", "mean_220")[i]]
                if target is None
                else pairs[i][source, target]["effect"]
            )
            y = 3 - pos + (0.16 if i == 0 else -0.16)
            right.plot(x, y, "o", color=col, ms=6.5)
            right.text(
                x + 0.016,
                y,
                f"{x:+.3f}",
                fontsize=9,
                color=col,
                va="center",
                bbox={"facecolor": "white", "edgecolor": "none", "pad": 0.25},
            )
    right.set(
        yticks=[3, 2, 1, 0],
        yticklabels=labels,
        ylim=(-0.53, 3.53),
        xlim=(-0.46, 0.14),
        xticks=[-0.4, -0.3, -0.2, -0.1, 0, 0.1],
    )
    right.set_xlabel("Near minus far (pooled standard deviations)", labelpad=9, fontsize=10)
    fig.text(
        0.01,
        0.023,
        "A   Four older mice per group. Lines show published 95% intervals.     B   Coronal mice. The top two rows average eligible target types.",
        fontsize=9,
    )
    done(fig, results, "filtered")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    saved = Path(__file__).resolve().parent / "results"
    parser.add_argument("--baseline", type=Path, default=saved)
    parser.add_argument("--output", type=Path, default=saved)
    args = parser.parse_args()
    draw(args.baseline, args.output)
