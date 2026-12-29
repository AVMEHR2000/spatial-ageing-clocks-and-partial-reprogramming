"""Plot neighbourhood sensitivity, regional clock transfer and intervention contrasts."""

import argparse
from pathlib import Path

import numpy as np
from check import read
from figures import blue, done, grey, plt, red, teal
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.lines import Line2D

FOCUS = {"NSC": teal, "Neuroblast": red}


def sensitivity(out):
    rows = read(out, "sensitivity")
    sizes = sorted({int(r["neighbours"]) for r in rows})
    types = list(dict.fromkeys(r["cell_type"] for r in rows))
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.9))
    fig.subplots_adjust(top=0.73, wspace=0.20, bottom=0.19)
    fig.text(0.125, 0.94, "Predicting age with larger neighbourhoods", fontsize=16, weight="bold")
    for ax, field, title in zip(
        axes, ["r", "mae_months"], ["Correlation with age", "Mean absolute error (months)"]
    ):
        lookup = {(r["cell_type"], int(r["neighbours"])): float(r[field]) for r in rows}
        ax.set_title(title, fontsize=11)
        ax.axvline(20, color=grey, ls="--", lw=1)
        ax.grid(axis="y", color="#e7edee")
        for ct in types:
            values = [lookup[ct, n] for n in sizes]
            focus = ct in FOCUS
            ax.plot(
                sizes,
                values,
                marker="o" if focus else None,
                ms=4.5,
                color=FOCUS.get(ct, "#bfcbce"),
                lw=2.2 if focus else 1.1,
                zorder=3 if focus else 1,
            )
        ax.set_xticks(sizes)
        ax.set_xlabel("Requested neighbours", labelpad=7)
    fig.legend(
        handles=[
            Line2D([], [], color=teal, marker="o", label="NSC"),
            Line2D([], [], color=red, marker="o", label="Neuroblast"),
            Line2D([], [], color="#bfcbce", label="12 other cell types"),
            Line2D([], [], color=grey, ls="--", label="Main analysis (20)"),
        ],
        loc="upper left",
        bbox_to_anchor=(0.115, 0.91),
        ncol=4,
        frameon=False,
    )
    fig.text(
        0.125,
        0.012,
        "Each point uses predictions for all cells of that type, holding out one mouse at a time across 20 mice.",
        fontsize=9,
    )
    done(fig, out, "sensitivity")


def transfer(out):
    rows = read(out, "regional_summary")
    selected = {r["cell_type"] for r in read(out, "sensitivity")}
    shown = sorted((r for r in rows if r["cell_type"] in selected), key=lambda r: -float(r["on_r"]))
    fig, (ax, b) = plt.subplots(
        1, 2, figsize=(10.5, 6.6), sharey=True, gridspec_kw={"width_ratios": [1.45, 1]}
    )
    fig.subplots_adjust(top=0.80, bottom=0.16, wspace=0.14, left=0.19, right=0.94)
    fig.text(0.19, 0.945, "How well do regional clocks transfer?", fontsize=16, weight="bold")
    ax.set_title("Correlation with age", fontsize=11)
    b.set_title("Test mouse also in training", fontsize=11)
    ax.set_yticks(range(len(shown)), [r["cell_type"] for r in shown])
    ax.set_ylim(len(shown) - 0.5, -0.5)
    ax.set_xlim(0, 1)
    ax.grid(axis="x", color="#edf1f1")
    b.set_xlim(0, 0.39)
    b.set_xticks([0, 0.1, 0.2, 0.3], ["0%", "10%", "20%", "30%"])
    for i, r in enumerate(shown):
        inside, outside = float(r["on_r"]), float(r["off_r"])
        if r["cell_type"] in FOCUS:
            for a in (ax, b):
                a.axhspan(i - 0.45, i + 0.45, color="#ecf4f3", zorder=-1)
            ax.get_yticklabels()[i].set_weight("bold")
        ax.plot([inside, outside], [i, i], color="#bdcacc", lw=2)
        ax.scatter(inside, i, color=blue, zorder=3, s=34)
        ax.scatter(outside, i, color=red, zorder=3, s=34)
        share = int(r["overlap_folds"]) / int(r["folds"])
        b.barh(i, share, color="#647f89", height=0.4)
        b.text(share + 0.01, i, f"{r['overlap_folds']} / {r['folds']}", fontsize=9, va="center")
    fig.legend(
        handles=[
            Line2D([], [], ls="none", marker="o", color=color, label=desc)
            for desc, color in [
                ("Within training subregion", blue),
                ("Outside training subregion", red),
            ]
        ],
        loc="upper left",
        bbox_to_anchor=(0.169, 0.928),
        frameon=False,
        ncol=2,
    )
    fig.text(
        0.19,
        0.064,
        "Within-region predictions are pooled. Outside correlations are averaged across training subregions.",
        fontsize=9,
    )
    fig.text(
        0.19,
        0.032,
        "Counts use positional pairing of sorted mouse IDs in the released data. Four additional types are in the CSV.",
        fontsize=9,
    )
    done(fig, out, "regional_transfer")


def interventions(out):
    rows = read(out, "intervention_regions")
    names = list(dict.fromkeys(r["cell_type"] for r in rows))
    regions = ["CTX", "STR", "CC/ACO", "VEN"]
    fig, axes = plt.subplots(1, 2, figsize=(9.5, 7.3), sharey=True)
    fig.subplots_adjust(top=0.83, bottom=0.18, left=0.21, right=0.97, wspace=0.13)
    fig.text(0.21, 0.95, "Predicted age differences by brain region", fontsize=16, weight="bold")
    fig.text(
        0.21,
        0.905,
        "Median predicted age in older intervention mice minus older controls, in months",
        fontsize=10,
    )
    cmap = LinearSegmentedColormap.from_list("differences", ["#084d70", "#fbfaf5", "#a23d22"])
    cmap.set_bad("#eff1f0")
    norm = Normalize(vmin=-5, vmax=5, clip=True)
    for ax, key, title in zip(axes, ["3f", "3g"], ["Exercise", "Partial reprogramming (OSKM)"]):
        selected = {(r["cell_type"], r["region"]): r["months"] for r in rows if r["panel"] == key}
        m = np.array([[float(selected.get((ct, reg)) or "nan") for reg in regions] for ct in names])
        img = ax.imshow(m, cmap=cmap, norm=norm, aspect="auto")
        ax.set_title(title, fontsize=11, pad=10)
        ax.set_yticks(range(len(names)), names)
        for label in ax.get_yticklabels():
            if label.get_text() in FOCUS:
                label.set_weight("bold")
        ax.set_xticks(range(len(regions)), regions, fontsize=9)
        ax.set_xticks(np.arange(0.5, 3), minor=True)
        ax.set_yticks(np.arange(0.5, len(names) - 1), minor=True)
        ax.tick_params(which="both", length=0)
        ax.grid(which="minor", color="white", lw=1.5)
        for i, ct in enumerate(names):
            for j, reg in enumerate(regions):
                v = m[i, j]
                if not np.isfinite(v):
                    label = "×" if (ct, reg) in selected else "—"
                    colour = "#7a888b"
                else:
                    label = f"{v:+.2f}" if abs(v) >= 0.005 else "0.00"
                    colour = "white" if abs(v) > 3.1 else "#153242"
                ax.text(j, i, label, ha="center", va="center", color=colour, fontsize=9.4)
    cax = fig.add_axes([0.21, 0.094, 0.34, 0.014])
    cb = fig.colorbar(img, cax=cax, orientation="horizontal", ticks=[-5, 0, 5], extend="both")
    cb.outline.set_visible(False)
    cax.tick_params(labelsize=8)
    fig.text(0.59, 0.094, "×  Below threshold      —  Cell type absent", fontsize=9)
    fig.text(
        0.21,
        0.022,
        "Both panels use the same scale. Blue indicates a lower predicted age. Colours saturate at ±5 months.",
        fontsize=9,
    )
    done(fig, out, "intervention_regions")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path(__file__).resolve().parent / "results")
    args = parser.parse_args()
    sensitivity(args.output)
    transfer(args.output)
    interventions(args.output)
