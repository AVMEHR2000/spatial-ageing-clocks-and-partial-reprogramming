"""Compare six old intervention groups with their age-matched control groups."""

from check import read
from figures import done, grey, plt, teal
from matplotlib.lines import Line2D


def draw(out):
    rows = read(out, "contrasts")
    fig, axes = plt.subplots(2, 1, figsize=(8.5, 5.5), sharex=True)
    fig.subplots_adjust(hspace=0.56, top=0.79)
    for ax, panel, title in zip(
        axes, ["3d", "3e"], ["Exercise vs sedentary", "Partial reprogramming vs control"]
    ):
        selected = [r for r in rows if r["panel"] == panel and " vs Old " in r["comparison"]]
        ax.set_title(title, fontsize=11, pad=8)
        ax.axvline(0, color="#82969c", linewidth=1.1, linestyle="--")
        ax.set_xlim(-11, 8)
        ax.set_xticks(range(-10, 9, 2))
        ax.grid(axis="x", color="#e2ecee", lw=0.75)
        ax.set_ylim(len(selected) - 0.5, -0.5)
        ax.set_yticks(range(len(selected)), [r["cell_type"] for r in selected])
        for i, row in enumerate(selected):
            for y, point, low, high, color, shape in [
                (i - 0.12, "published", "paper_low", "paper_high", grey, "s"),
                (i + 0.12, "months", "low", "high", teal, "o"),
            ]:
                ax.plot([float(row[low]), float(row[high])], [y, y], color=color, lw=1.6)
                ax.plot(float(row[point]), y, shape, color=color, ms=5)
            ax.text(
                1.02,
                i,
                f"{float(row['months']):+.2f}",
                va="center",
                transform=ax.get_yaxis_transform(),
                color=teal,
                weight="bold",
            )
    axes[1].set_xlabel("Difference in median predicted age (months)", labelpad=8)
    fig.text(0.125, 0.96, "Predicted age in older mice", fontsize=15, weight="bold")
    fig.legend(
        handles=[
            Line2D([], [], marker="s", color=grey, label="Sun et al., Table S12"),
            Line2D([], [], marker="o", color=teal, label="Reproduction"),
        ],
        loc="upper left",
        bbox_to_anchor=(0.11, 0.95),
        frameon=False,
        ncol=2,
    )
    fig.text(
        0.125,
        -0.055,
        "Lines show 95% bootstrap intervals. Each group contains four mice.",
        fontsize=9,
        color="#526973",
    )
    done(fig, out, "interventions")
