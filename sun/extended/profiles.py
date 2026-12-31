"""Age trajectories for Figure 1 and alternative cluster numbers in Extended Data 4."""

from common import np, OUT, save
from maps import plt
from scipy.interpolate import splrep, BSpline
from scipy.stats import pearsonr
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch

INK = "#14394c"
COLORS = [
    "#b22222",
    "#e77f7b",
    "#c99e74",
    "#ce9506",
    "#777777",
    "#82851a",
    "#bdb76b",
    "#6495ed",
    "#4169e1",
]


def profiles(z, labels, mapping, ages):
    k = len(np.unique(labels))
    order = list(mapping) if k == 9 else list(range(k))
    rows, cols = {3: (1, 3), 9: (3, 3), 15: (5, 3)}[k]
    fig, axes = plt.subplots(
        rows, cols, figsize=(11, 2.4 * rows + 1.4), sharex=True, sharey=True, squeeze=False
    )
    fine = np.linspace(min(ages), max(ages), 500)
    output = []
    for i, cl in enumerate(order):
        ax = axes.flat[i]
        m = z[labels == cl]
        q = np.percentile(m, [25, 50, 75], axis=0)
        lines = [BSpline(*splrep(ages, u, s=len(ages)))(fine) for u in q]
        r = pearsonr(ages, q[1]).statistic
        title = mapping[cl] if k == 9 else f"Cluster {cl + 1}"
        color = COLORS[i] if k == 9 else "#167c79"
        for a, v in zip(ages, q.T):
            output.append(
                dict(
                    cluster=cl,
                    name=title,
                    count=len(m),
                    age=a,
                    lower=v[0],
                    median=v[1],
                    upper=v[2],
                    r=r,
                )
            )
        ax.axhline(0, color="#c3cdd2", lw=0.8)
        ax.fill_between(fine, lines[0], lines[2], color=color, alpha=0.22)
        ax.scatter(ages, q[1], color=color, s=8)
        ax.plot(fine, lines[1], color=color, lw=2)
        ax.set_title(f"{title}   ·   {len(m):,}", fontsize=10, color=INK, loc="left", weight="bold")
        ax.set_title(f"r = {r:.2f}", loc="right", color=INK, fontsize=9)
        ax.spines[["top", "right"]].set_visible(False)
        ax.set_xticks([5, 10, 15, 20, 25, 30, 35])
        ax.tick_params(labelsize=8)
    save(f"profile_quantiles_{k}", output)
    fig.suptitle(
        f"Gene expression across age in {k} trajectory clusters",
        color=INK,
        fontsize=15,
        weight="bold",
        y=0.98,
    )
    fig.supylabel("Standardized expression", x=0.02, fontsize=10)
    fig.supxlabel("Mouse age in months", y=0.035, fontsize=10)
    fig.subplots_adjust(
        left=0.085,
        right=0.98,
        bottom=0.45 / (rows + 1),
        top=1 - 0.28 / (rows + 0.3),
        hspace=0.45,
        wspace=0.18,
    )
    fig.savefig(OUT / f"profiles_{k}.png", dpi=165)
    plt.close(fig)


def membership(rows, mapping, d):
    regions = ["CTX_L1/MEN", "CTX_L2/3", "CTX_L4/5/6", "STR_CP/ACB", "STR_LS/NDB", "CC/ACO", "VEN"]
    names = list(mapping.values())
    cols = COLORS + ["#edf1f2"]
    types = d["celltype_levels"]
    lookup = {(a["gene"], a["stratum"]): a for a in rows}
    fig, axes = plt.subplots(1, 4, figsize=(13, 7.6), sharey=True)
    for ax, (gene, field) in zip(
        axes, [(g, t) for g in ["Stat1", "Gamt"] for t in ["published", "assigned"]]
    ):
        labels = np.full((len(types), len(regions)), len(names))
        for i, ct in enumerate(types):
            for j, reg in enumerate(regions):
                a = lookup.get((gene, ct + "_" + reg))
                if a:
                    labels[i, j] = names.index(a[field])
        ax.imshow(
            labels,
            aspect="auto",
            cmap=ListedColormap(cols),
            vmin=0,
            vmax=len(names),
            interpolation="nearest",
        )
        ax.set_xticks(range(len(regions)), regions, rotation=47, ha="right", fontsize=8)
        ax.set_yticks(range(len(types)), types, fontsize=9)
        ax.set_xticks(np.arange(len(regions) + 1) - 0.5, minor=True)
        ax.set_yticks(np.arange(len(types) + 1) - 0.5, minor=True)
        ax.grid(which="minor", color="white", linewidth=1)
        ax.tick_params(which="both", length=0)
        for sp in ax.spines.values():
            sp.set_visible(False)
        label = "published" if field == "published" else "refitted"
        ax.set_title(f"{gene}  ·  {label}", color=INK, weight="bold", fontsize=11)
    fig.suptitle(
        "Trajectory assignments by subregion and cell type",
        color=INK,
        fontsize=15,
        weight="bold",
        y=0.97,
    )
    fig.subplots_adjust(top=0.87, bottom=0.26, left=0.12, right=0.99, wspace=0.09)
    fig.legend(
        handles=[Patch(facecolor=c, label=n) for n, c in zip(names + ["Missing"], cols)],
        loc="lower center",
        ncols=5,
        fontsize=9,
        frameon=False,
        bbox_to_anchor=(0.52, 0.025),
    )
    fig.savefig(OUT / "membership.png", dpi=165)
    plt.close(fig)
