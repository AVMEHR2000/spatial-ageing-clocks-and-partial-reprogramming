"""Plot the change in predicted age and direct cross-cohort smoothing inputs."""

import argparse
from pathlib import Path

import numpy as np
from check import index, read
from figures import blue, done, grey, plt, red
from matplotlib.lines import Line2D
from matplotlib.ticker import PercentFormatter


def draw(out):
    spatial = read(out, "allen_spatial")
    rows = index(
        [r for r in spatial if r["sheet"] == "main" and r["comparison"] == "Old vs Young"],
        "cell_type",
        "variant",
    )
    types = sorted({n for n, _ in rows}, key=lambda n: -float(rows[n, "separate"]["months"]))
    graphs = [
        r
        for r in read(out, "allen_graphs")
        if r["variant"] == "shared" and int(r["lps"]) and int(r["controls"])
    ]
    fig, (left, right) = plt.subplots(
        1, 2, figsize=(11.4, 6.6), gridspec_kw={"width_ratios": [1.45, 1]}
    )
    fig.subplots_adjust(left=0.185, right=0.96, top=0.725, bottom=0.20, wspace=0.18)
    fig.text(
        0.01,
        0.935,
        "How the section labels affect the Allen comparison",
        fontsize=17,
        weight="bold",
    )
    fig.text(
        0.01,
        0.884,
        "Panel A uses the 300-gene clocks with SpaGE. Panel B counts direct graph connections in the two reused section labels.",
        fontsize=10,
    )
    fig.legend(
        handles=[
            Line2D([], [], color=c, marker=m, lw=0, markersize=7, label=t)
            for c, m, t in [(red, "o", "Donor and slice"), (blue, "D", "Cohort, donor and slice")]
        ],
        loc="upper left",
        bbox_to_anchor=(0.17, 0.863),
        ncol=2,
        frameon=False,
        columnspacing=1.6,
        handletextpad=0.25,
    )
    left.set_title("A    Old minus young controls", fontsize=12)
    right.set_title("B    Young controls linked to LPS cells", fontsize=12)
    left.axvline(0, color=grey, ls="--", lw=1, zorder=0)
    left.set(
        yticks=np.arange(len(types)), yticklabels=types, xlim=(-0.85, 6.38), xticks=np.arange(0, 7)
    )
    right.set(yticks=[], xlim=(0, 1.22), xticks=[0, 0.25, 0.5, 0.75, 1])
    right.xaxis.set_major_formatter(PercentFormatter(1))
    for ax in (left, right):
        ax.set_ylim(len(types) - 0.45, -0.65)
        ax.set_axisbelow(True)
        ax.grid(axis="x", color="#e8eef0", lw=0.8)
    for i, name in enumerate(types):
        for ax in (left, right):
            if i % 2 == 0:
                ax.axhspan(i - 0.42, i + 0.42, color="#f2f6f7", zorder=-2)
        a, b = [float(rows[name, variant]["months"]) for variant in ["shared", "separate"]]
        left.plot([a, b], [i, i], color="#8c9fa7", lw=2, zorder=1)
        left.plot(a, i, "o", color=red, ms=8.5, mec="white", mew=0.7)
        left.plot(b, i, "D", color=blue, ms=5.5, mec="white", mew=0.6)
        selected = [r for r in graphs if r["cell_type"] == name]
        fraction = sum(int(r["receiving_controls"]) for r in selected) / sum(
            int(r["controls"]) for r in selected
        )
        right.barh(i, fraction, height=0.5, color=red)
        right.text(fraction + 0.02, i, f"{fraction:.1%}", va="center", fontsize=9)
    left.set_xlabel("Difference in median predicted age (months)", labelpad=10)
    right.set_xlabel("Controls with at least one LPS input", labelpad=10)
    fig.text(
        0.01,
        0.062,
        "Both cohorts use donor 12, slices 0 and 1. Including the cohort removes all direct links between cohorts.",
        fontsize=9.5,
    )
    fig.text(
        0.01,
        0.025,
        "Both estimates use the same cells. The percentages describe the ten cell types shown, within the two reused labels only.",
        fontsize=9.5,
    )
    done(fig, out, "allen")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path(__file__).resolve().parent / "results")
    draw(parser.parse_args().output)
