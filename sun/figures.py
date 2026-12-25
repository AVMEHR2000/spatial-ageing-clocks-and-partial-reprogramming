"""Draw the main coronal comparisons from the calculated tables."""

import matplotlib
import numpy as np
from check import read

matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "axes.spines.right": False,
        "axes.spines.top": False,
        "axes.spines.left": False,
        "axes.edgecolor": "#b9c9cc",
        "ytick.major.size": 0,
        "xtick.major.size": 3,
        "font.size": 10,
        "text.color": "#173447",
        "axes.labelcolor": "#173447",
        "xtick.color": "#344d5b",
        "ytick.color": "#344d5b",
        "axes.titleweight": "bold",
        "axes.titlelocation": "left",
        "axes.titlepad": 14,
    }
)
blue = "#176c89"
red = "#b44929"
teal = "#007765"
grey = "#73858a"


def done(fig, out, name):
    fig.savefig(
        out / (name + ".png"), dpi=165, bbox_inches="tight", pad_inches=0.26, facecolor="white"
    )
    plt.close(fig)


def clocks(out):
    by_type = {}
    for r in read(out, "clocks"):
        d = by_type.setdefault(r["cell_type"], {"cell_type": r["cell_type"]})
        key = "spatial" if r["method"] == "SpatialSmooth" else "raw"
        d[key + "_r"] = float(r["r"])
        d[key + "_mae"] = float(r["mae"])
    data = sorted(by_type.values(), key=lambda r: r["spatial_r"])
    fig, ax = plt.subplots(1, 2, figsize=(11, 6.6), gridspec_kw={"wspace": 0.13})
    for j, (k1, k2, title) in enumerate(
        [
            ("raw_r", "spatial_r", "Correlation with age"),
            ("raw_mae", "spatial_mae", "Mean absolute error in months"),
        ]
    ):
        a = ax[j]
        for i, r in enumerate(data):
            x, y = float(r[k1]), float(r[k2])
            a.plot([x, y], [i, i], color="#bdcdd0", lw=2, zorder=1)
            a.scatter(x, i, c=grey, s=33, zorder=2, label="SingleCell" if i == 0 else None)
            a.scatter(y, i, c=teal, s=40, zorder=2, label="SpatialSmooth" if i == 0 else None)
            if r["cell_type"] in ("NSC", "Neuroblast"):
                a.axhspan(i - 0.47, i + 0.47, color="#eaf4f1", zorder=0)
        a.set_yticks(
            range(len(data)), [r["cell_type"] for r in data] if not j else [""] * len(data)
        )
        a.set_ylim(-0.6, len(data) - 0.3)
        a.set_title(title)
        a.grid(axis="x", alpha=0.16)
    ax[0].legend(loc="upper left", frameon=False)
    fig.suptitle(
        "Age prediction in held-out mice",
        x=0.125,
        y=1.04,
        ha="left",
        fontsize=17,
        fontweight="bold",
    )
    fig.text(
        0.125,
        0.025,
        "Each mouse was held out once. Both metrics are calculated over individual cells.",
        fontsize=10,
        color="#475f69",
    )
    done(fig, out, "clock_performance")


def trends(out):
    fractions = read(out, "fractions")
    by_mouse = {r["mouse"]: float(r["age"]) for r in read(out, "mice")}
    fig, ax = plt.subplots(1, 3, figsize=(10.8, 3.3), gridspec_kw={"wspace": 0.33})
    for a, ct, col in zip(ax, ["NSC", "Neuroblast", "T cell"], [blue, teal, red]):
        sample = [r for r in fractions if r["cell_type"] == ct and r["region"] == "all regions"]
        ages = np.array([by_mouse[r["mouse"]] for r in sample])
        y = np.array([100 * float(r["fraction"]) for r in sample])
        corr = np.corrcoef(ages, y)[0, 1]
        a.scatter(ages, y, color=col, s=29)
        a.plot(np.sort(ages), np.polyval(np.polyfit(ages, y, 1), np.sort(ages)), color=col, lw=1.2)
        a.set_title(f"{ct}     r = {corr:.2f}", fontsize=12)
        a.set_xlabel("Mouse age (months)")
        a.set_ylim(bottom=0)
        a.grid(axis="y", alpha=0.18)
    ax[0].set_ylabel("Percentage of cells")
    fig.suptitle(
        "Cell composition across 20 coronal sections",
        x=0.125,
        y=1.1,
        ha="left",
        fontsize=16,
        fontweight="bold",
    )
    done(fig, out, "composition")


def draw(out):
    trends(out)
    clocks(out)
