"""Spatial and expression panels for Figure 1 and Extended Data 1–2."""

import json
from common import np, h5py, meta, blocks, datafile, OUT, save, level
from maps import PALETTE, plt, Line2D

INK = "#14394c"
GENES = ["Stat1", "Gamt", "Mki67", "Dcx", "Egfr"]
AGES = [3.4, 15.8, 28.5]
Q = np.linspace(0, 1, 1001)


def collect(key, ax):
    d = meta(key)
    markers = json.loads((OUT.parent / "marker_panels.json").read_text())[key]
    names = sum(markers.values(), [])
    targets = list(dict.fromkeys(names + GENES))
    lookup = [list(d["genes"]).index(g) for g in targets]
    marker_ix = [targets.index(g) for g in names]
    x = np.empty((len(d["age"]), len(targets)), np.float32)
    q = {}
    with h5py.File(datafile(key)) as f:
        for j, s in blocks(d):
            counts = f["X"][s]
            values = np.log1p(counts / (counts.sum(1, keepdims=True) / 250.0))
            x[s] = values[:, lookup]
            if key.endswith("coronal"):
                q[d["age"][s.start]] = np.quantile(values, Q, overwrite_input=True)
    # Pooled within-dataset standardization, with a summary per released label.
    means = x.mean(axis=0, dtype=np.float64)
    sd = x.std(axis=0, dtype=np.float64, ddof=1)
    assert np.all(sd > 0)
    by_type = []
    summary = []
    for c, ct in enumerate(d["celltype_levels"]):
        avg = x[d["celltype"] == c].mean(0, dtype=np.float64)
        z = (avg - means) / sd
        by_type.append(z[marker_ix])
        for g, i in zip(names, marker_ix):
            summary.append(dict(cell_type=ct, marker=g, mean_log_expression=avg[i], mean_z=z[i]))
    save(key + "_markers", summary)
    img = ax.imshow(by_type, aspect="auto", cmap="RdBu_r", vmin=-2, vmax=2, interpolation="nearest")
    ax.set_yticks(range(len(by_type)), d["celltype_levels"], fontsize=8)
    ax.set_xticks(range(len(names)), names, rotation=90, fontsize=8)
    ax.tick_params(length=0)
    ax.set_title(
        ("Coronal" if key.endswith("coronal") else "Sagittal") + " sections",
        loc="left",
        color=INK,
        weight="bold",
    )
    if q:
        quantiles(q)
        expression = x[:, [targets.index(g) for g in GENES]]
        spatial(d, expression)
    return img


def quantiles(q):
    ages = sorted(q)
    save(
        "expression_quantiles",
        [dict(quantile=v, **{str(a): q[a][i] for a in ages}) for i, v in enumerate(Q)],
    )
    pairs = [(ages[0], ages[-1])] + list(
        np.random.default_rng(2025).choice(ages, (4, 2), replace=False)
    )
    fig, axes = plt.subplots(1, 5, figsize=(14, 3.8), sharex=True, sharey=True)
    limit = max(max(s) for s in q.values()) * 1.04
    for ax, (a, b) in zip(axes, pairs):
        ax.plot([0, limit], [0, limit], lw=0.8, ls="--", color="#768992")
        ax.scatter(q[a], q[b], s=7, color="#067976")
        ax.set_title(f"{a:g} vs {b:g} months", fontsize=11, color=INK)
        ax.set_aspect("equal")
        ax.spines[["top", "right"]].set_visible(False)
    fig.suptitle(
        "Expression quantiles across cells and genes", weight="bold", color=INK, fontsize=16
    )
    fig.supxlabel("First mouse  ·  log-normalized expression", fontsize=10)
    fig.supylabel("Second mouse", fontsize=10)
    fig.tight_layout()
    fig.savefig(OUT / "expression_quantiles.png", dpi=145)
    plt.close(fig)


def spatial(d, x):
    seq = sorted((d["age"][s.start], s) for j, s in blocks(d))
    types = list(d["celltype_levels"])
    cls = d["celltype"]
    scales = np.quantile(x, 0.99, axis=0)
    # If fewer than 1% of cells express a gene use the positive 99th percentile.
    for i in np.flatnonzero(scales <= 0):
        scales[i] = np.quantile(x[x[:, i] > 0, i], 0.99)
    save(
        "section_expression",
        [
            dict(
                mouse=level(d, "mouse_id", s.start),
                age=a,
                gene=g,
                mean_log_expression=x[s, i].mean(dtype=np.float64),
                positive_cells=int((x[s, i] > 0).sum()),
                cells=s.stop - s.start,
                plot_max=scales[i],
            )
            for a, s in seq
            for i, g in enumerate(GENES)
        ],
    )
    rng = np.random.default_rng(452)
    for spec, title in [
        ("celltypes", "Cell types in all coronal sections"),
        ("locations", "Locations of neural stem cells and T cells"),
        ("Stat1", "Stat1 expression across the lifespan"),
        ("Gamt", "Gamt expression across the lifespan"),
        ("niche", "Marker expression in three coronal sections"),
    ]:
        niche = spec == "niche"
        fig, axes = plt.subplots(4, 3 if niche else 5, figsize=(11, 11) if niche else (15, 11))
        fig.subplots_adjust(
            left=0.085 if niche else 0.018,
            right=0.99,
            top=0.90,
            bottom=0.15 if spec == "celltypes" else 0.09,
            hspace=0.22,
            wspace=0.04,
        )
        fig.suptitle(title, fontsize=18, weight="bold", color=INK, y=0.975)
        for k, ax in enumerate(axes.flat):
            if niche:
                i = [0, 2, 3, 4][k // 3]
                a, s = next((a, s) for a, s in seq if np.isclose(a, AGES[k % 3]))
                if k % 3 == 0:
                    ax.text(
                        -0.06,
                        0.5,
                        GENES[i],
                        ha="right",
                        va="center",
                        weight="bold",
                        color=INK,
                        transform=ax.transAxes,
                    )
            else:
                a, s = seq[k]
            xy = d["xy"][s]
            if spec == "celltypes":
                order = rng.permutation(len(xy))
                ax.scatter(*xy[order].T, c=np.array(PALETTE)[cls[s][order]], s=0.35, lw=0)
            elif spec == "locations":
                ax.scatter(*xy.T, color="#e1e4e6", s=0.34, lw=0)
                for ct, col in [("NSC", "#0c5ba8"), ("T cell", "#c12739")]:
                    ax.scatter(*xy[cls[s] == types.index(ct)].T, color=col, s=3.0, lw=0)
            else:
                if not niche:
                    i = GENES.index(spec)
                u = x[s, i]
                order = np.argsort(u)
                ax.scatter(
                    *xy[order].T,
                    c=u[order],
                    s=0.85 if niche and i else 0.55,
                    lw=0,
                    cmap="Blues" if i == 1 else "Reds",
                    vmin=0,
                    vmax=scales[i],
                )
            if not niche or k < 3:
                ax.set_title(f"{a:g} months", fontsize=10.5, color=INK)
            if niche and i:
                ax.set(xlim=(-1600, 1600), ylim=(-1000, 1300))
            else:
                ax.set(xlim=(-4400, 4400), ylim=(-3400, 3450))
            ax.set_aspect("equal")
            ax.set_axis_off()
        if spec in ("locations", "celltypes"):
            entries = (
                list(zip(types, PALETTE))
                if spec == "celltypes"
                else [("NSC", "#0c5ba8"), ("T cell", "#c12739"), ("Other cells", "#e1e4e6")]
            )
            handles = [Line2D([], [], marker="o", ms=7, lw=0, color=c, label=t) for t, c in entries]
            fig.legend(
                handles=handles,
                ncols=6 if spec == "celltypes" else 3,
                frameon=False,
                loc="lower center",
                bbox_to_anchor=(0.5, 0.018),
                fontsize=10,
            )
        else:
            txt = "Colour runs from zero to the gene-specific upper limit across all mice. Each panel represents one section."
            if niche:
                txt = "The lower three rows show the same central window around the ventricles. Each gene uses a common scale across mice."
            fig.text(0.5, 0.028, txt, ha="center", fontsize=10, color=INK)
        fig.savefig(OUT / ("sections_" + spec + ".png"), dpi=135)
        plt.close(fig)


if __name__ == "__main__":
    fig, axes = plt.subplots(2, 1, figsize=(16, 10.5))
    for k, ax in zip(["aging_coronal", "aging_sagittal"], axes):
        img = collect(k, ax)
    fig.subplots_adjust(left=0.105, right=0.94, hspace=0.44, bottom=0.115, top=0.91)
    fig.colorbar(
        img,
        ax=axes,
        fraction=0.022,
        pad=0.02,
        shrink=0.75,
        label="Mean standardized expression",
        extend="both",
    )
    fig.suptitle("Marker expression by annotated cell type", weight="bold", color=INK, fontsize=17)
    fig.savefig(OUT / "markers.png", dpi=145)
