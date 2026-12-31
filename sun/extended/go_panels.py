"""Recreate published pathway displays using notebook ranking and table precision."""

from collections import defaultdict
from common import np, meta, save, OUT
from maps import plt
from pathways import read


def original_order(rows):
    # The notebooks sort the printed Fisher column using pandas 1.5.3.
    # Preserve the order of tied values as in NumPy 1.22.4 indirect quicksort.
    key = lambda row: float(row["published_p"])
    if len(rows) < 17:
        return sorted(rows, key=key)
    a = rows.copy()
    last = len(a) - 1
    mid = last // 2
    for i, j in [(0, mid), (mid, last), (0, mid)]:
        if key(a[i]) > key(a[j]):
            a[i], a[j] = a[j], a[i]
    pivot = key(a[mid])
    a[mid], a[last - 1] = a[last - 1], a[mid]
    lo, hi = 0, last - 1
    while True:
        lo += 1
        hi -= 1
        while key(a[lo]) < pivot:
            lo += 1
        while key(a[hi]) > pivot:
            hi -= 1
        if lo >= hi:
            break
        a[lo], a[hi] = a[hi], a[lo]
    a[lo], a[last - 1] = a[last - 1], a[lo]
    return original_order(a[:lo]) + [a[lo]] + original_order(a[lo + 1 :])


def chart(name, title, labels, sheets, by_sheet, colors):
    terms = []
    matrix = {}
    for sheet in sheets:
        ranked = original_order(by_sheet[sheet])
        assert all(
            float(a["published_p"]) <= float(b["published_p"]) for a, b in zip(ranked, ranked[1:])
        )
        for r in ranked[:3]:
            if r["term"] not in terms:
                terms.append(r["term"])
        for r in ranked:
            matrix[sheet, r["term"]] = float(r["published_p"])
    a = np.array([[matrix.get((sheet, t), np.nan) for sheet in sheets] for t in terms])
    height = len(terms) * 0.215 + 2.55
    fig, ax = plt.subplots(figsize=(16.5, height))
    fig.subplots_adjust(left=0.57, right=0.94, bottom=1.6 / height, top=1 - 0.70 / height)
    m = ax.imshow(-np.log10(a), aspect="auto", cmap=colors, vmin=0, interpolation="nearest")
    ax.set_xticks(np.arange(len(sheets)), labels, rotation=47, ha="right", fontsize=9)
    ax.set_yticks(np.arange(len(terms)), terms, fontsize=9)
    ax.tick_params(length=0)
    ax.set_xticks(np.arange(len(sheets) + 1) - 0.5, minor=True)
    ax.set_yticks(np.arange(len(terms) + 1) - 0.5, minor=True)
    ax.grid(which="minor", color="#e0e5e6", lw=0.4)
    ax.tick_params(which="minor", length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)
    fig.suptitle(title, fontsize=15, y=1 - 0.16 / height, weight="bold", color="#14394c")
    fig.colorbar(
        m, ax=ax, fraction=0.04, pad=0.035, shrink=0.78, label="−log₁₀ of listed Fisher p-value"
    )
    fig.text(
        0.48,
        0.22 / height,
        "Each column contributes up to three terms. White cells have no entry in the published worksheet.",
        ha="center",
        color="#14394c",
    )
    fig.savefig(OUT / f"{name}.png", dpi=145, bbox_inches="tight", pad_inches=0.16)
    plt.close(fig)
    return [dict(figure=name, row=i + 1, term=t) for i, t in enumerate(terms)]


if __name__ == "__main__":
    cell_types = meta("aging_coronal")["celltype_levels"]
    out = []
    for number in [8, 9, 11]:
        by_sheet = defaultdict(list)
        for r in read(f"go_table{number}"):
            by_sheet[r["sheet"]].append(r)
        if number == 9:
            labels = [
                "Increasing Late",
                "Increasing Gradual",
                "Midlife Trough",
                "Early Peak",
                "Midlife Peak",
                "Late Peak",
                "Midlife Decrease",
                "Decreasing Early",
                "Decreasing Gradual",
            ]
            out.extend(
                chart(
                    "go_ed4c",
                    "Oligodendrocyte trajectories in CC/ACO",
                    labels,
                    labels,
                    by_sheet,
                    "Purples",
                )
            )
            continue
        for sign, label, colors in [("increasing", "a", "Reds"), ("decreasing", "b", "Blues")]:
            up = sign == "increasing"
            if number == 8:
                name = "go_s1" + label
                title = f"Genes {sign} with age"
                labels = list(cell_types)
                sheets = [t.replace("-", ".").replace(" ", ".") + "_" + sign for t in labels]
            else:
                name = "go_ed5" + ("e" if up else "f")
                title = (
                    "Positive" if up else "Negative"
                ) + " coefficients in spatial ageing clocks"
                labels = [t for t in cell_types if t + "_" + sign in by_sheet]
                sheets = [t + "_" + sign for t in labels]
            out.extend(chart(name, title, labels, sheets, by_sheet, colors))
    save("go_panel_terms", out)
