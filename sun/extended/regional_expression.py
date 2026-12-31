"""Supplementary Fig. 1c. Distinguish the three descriptions of preprocessing."""

import random
from common import np, h5py, datafile, blocks, meta, save, table, OUT
from maps import plt


def run():
    d = meta("aging_coronal")
    genes = np.isin(d["genes"], [r[0] for r in table(7)[1:]])
    assert genes.sum() == 220
    parts = sorted((d["age"][s.start], s) for j, s in blocks(d))
    parts = parts[:5] + parts[-5:]
    regions = ["CTX_L1/MEN", "CTX_L2/3", "CTX_L4/5/6", "STR_CP/ACB", "STR_LS/NDB", "CC/ACO"]
    reg = list(d["subregion_levels"])
    names = list(d["celltype_levels"])
    groups = {}
    for c, ct in enumerate(names):
        groups[ct] = [
            [
                np.flatnonzero((d["celltype"][s] == c) & (d["subregion"][s] == reg.index(r)))
                for a, s in parts
            ]
            for r in regions
        ]
    minimum = {ct: min(len(u) for row in g for u in row) for ct, g in groups.items()}
    save(
        "regional_eligibility",
        [dict(cell_type=ct, minimum=m, eligible=m >= 20) for ct, m in minimum.items()],
    )
    # Only the ten extreme ages are needed. Load one section at a time.
    samples = {}
    with h5py.File(datafile("aging_coronal")) as f:
        for i, (a, s) in enumerate(parts):
            counts = f["X"][s]
            for ct in names:
                if minimum[ct] < 20:
                    continue
                for j, r in enumerate(regions):
                    local = groups[ct][j][i]
                    raw = counts[local]
                    samples[(ct, j, i)] = (raw, raw / d["volume"][s][local, None])
    results = []
    for ct in names:
        if minimum[ct] < 20:
            continue
        for j, r in enumerate(regions):
            for it in range(20):
                rng = random.Random(42 + it)
                data = []
                for i in range(10):
                    raw, vol = samples[ct, j, i]
                    u = rng.sample(range(len(raw)), minimum[ct])
                    # The script filters before normalization. The Methods filter after.
                    v = raw[u][:, genes].mean(0)
                    z = vol[u].mean(0)
                    a = vol[u[:20]].mean(0)
                    data.append(
                        [
                            np.log1p(250 * v / v.sum()),
                            np.log1p(250 * z / z.sum())[genes],
                            np.log2(1 + 250 * a / a.sum())[genes],
                        ]
                    )
                diff = np.abs(np.mean(data[5:], axis=0) - np.mean(data[:5], axis=0)).mean(axis=1)
                results.append(
                    dict(
                        cell_type=ct,
                        subregion=r,
                        iteration=it,
                        minimum_cells=minimum[ct],
                        script_raw_log1p=diff[0],
                        methods_volume_log1p=diff[1],
                        caption_20_log2=diff[2],
                    )
                )
    save("regional_expression", results)
    types = [ct for ct in names if minimum[ct] >= 20]
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.7), sharey=True)
    for ax, field, title in zip(
        axes,
        ["script_raw_log1p", "methods_volume_log1p", "caption_20_log2"],
        [
            "Script  ·  counts, natural log",
            "Methods  ·  volume, natural log",
            "Caption  ·  20 cells, log₂",
        ],
    ):
        z = [
            [
                np.mean([s[field] for s in results if s["cell_type"] == ct and s["subregion"] == r])
                for r in regions
            ]
            for ct in types
        ]
        img = ax.imshow(z, aspect="auto", cmap="YlGnBu")
        ax.set_xticks(range(len(regions)), regions, rotation=35, ha="right", fontsize=9)
        ax.set_yticks(range(len(types)), types, fontsize=9)
        ax.set_title(title, fontsize=10, color="#14394c")
        fig.colorbar(img, ax=ax, shrink=0.8, fraction=0.05)
    fig.suptitle(
        "Mean absolute expression change between five young and five old mice",
        fontsize=15,
        weight="bold",
        color="#14394c",
    )
    fig.text(
        0.5,
        0.015,
        "Each panel has its own scale. Each value averages 20 subsamples of the same ten mice.",
        ha="center",
        fontsize=10,
    )
    fig.tight_layout(rect=(0, 0.06, 1, 0.95))
    fig.savefig(OUT / "regional_expression.png", dpi=155)
    plt.close(fig)
    print("Subregions", len(regions), "eligible types", types, "rows", len(results))


if __name__ == "__main__":
    run()
