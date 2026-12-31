"""Rebuild the four enrichment tables from independently derived gene sets.

Use the versioned SQLite data inside the Bioconductor source packages.
No R package code or downloaded scripts are executed. Study worksheets
are used only for the final comparison.
"""

from collections import defaultdict
from contextlib import closing
from functools import lru_cache
import hashlib, io, json, shutil, sqlite3, tarfile, zipfile
from common import np, ROOT, CACHE, OUT, save, openpyxl, meta
from pathways import read
from scipy.stats import hypergeom


def database(stem):
    name = f"{stem}.db_3.18.0.tar.gz"
    archive = ROOT / name
    info = json.loads((OUT.parent / "inputs.json").read_text())[name]
    with archive.open("rb") as h:
        if hashlib.file_digest(h, "sha256").hexdigest() != info["sha256"]:
            raise ValueError(f"Incorrect annotation archive {name}")
    file = CACHE / (stem + ".sqlite")
    if not file.exists():
        with tarfile.open(archive, mode="r:gz") as tg:
            member = tg.getmember(f"{stem}.db/inst/extdata/{file.name}")
            if not member.isfile():
                raise ValueError(member.name)
            with tg.extractfile(member) as src, file.with_suffix(".tmp").open("wb") as out:
                shutil.copyfileobj(src, out)
        file.with_suffix(".tmp").replace(file)
    with file.open("rb") as h:
        if hashlib.file_digest(h, "sha256").hexdigest() != info["sqlite_sha256"]:
            raise ValueError(f"Incorrect annotation file {file.name}")
    return closing(sqlite3.connect(file.resolve().as_uri() + "?mode=ro&immutable=1", uri=True))


def annotations(genes):
    parents = defaultdict(set)
    with database("GO") as g:
        names = dict(g.execute("SELECT go_id,term FROM go_term WHERE ontology='BP'"))
        for t, p in g.execute("""SELECT a.go_id, b.go_id FROM go_bp_parents e
            JOIN go_term a ON e._id=a._id JOIN go_term b ON e._parent_id=b._id"""):
            if p.startswith("GO:"):
                parents[t].add(p)

    @lru_cache(None)
    def ancestors(t):
        return {t}.union(*(ancestors(p) for p in parents[t]))

    with database("org.Mm.eg") as db:

        def pairs(table):
            sql = (
                f"SELECT DISTINCT symbol,go_id FROM gene_info JOIN {table} USING(_id) WHERE symbol IN ("
                + ",".join("?" for _ in genes)
                + ")"
            )
            return set(db.execute(sql, genes))

        expanded = {(gene, t) for gene, go in pairs("go_bp") for t in ancestors(go)}
        assert expanded == pairs("go_bp_all")
    categories = defaultdict(set)
    for symbol, term in expanded:
        categories[term].add(symbol)
    print("Validated gene–term assignments", len(expanded), flush=True)
    return categories, names


def sets(d):
    chosen = defaultdict(set)
    for r in read("gene_age"):
        ct = r["cell_type"].replace(" ", ".").replace("-", ".")
        for sign, direction in [(1, "increasing"), (-1, "decreasing")]:
            key = (8, f"{ct}_{direction}")
            genes = chosen[key]
            if sign * float(r["rho"]) > 0.3 and sign * float(r["low" if sign == 1 else "high"]) > 0:
                genes.add(r["gene"])
    for r in read("trajectories"):
        if r["stratum"] == "Oligodendrocyte_CC/ACO":
            chosen[9, r["assigned"]].add(r["gene"])
    for c, ct in enumerate(d["celltype_levels"]):
        if ct in ("Neuron-Inhibitory", "B cell", "Neutrophil", "VLMC"):
            continue
        with np.load(CACHE / f"cv_spatial_{c}.npz") as f:
            assert f["cell_type"] == ct
            for sign, direction in [(1, "increasing"), (-1, "decreasing")]:
                beta = sign * f["scaled"]
                index = np.argsort(-beta)[: min(50, int((beta > 0).sum()))]
                chosen[11, f"{ct}_{direction}"] = set(d["genes"][index])
    for r in read("endothelial_exercise"):
        if float(r["p"]) >= 0.05:
            continue
        change = float(r["linear_difference"])
        if change == 0:
            continue
        sign = "Increasing" if change > 0 else "Decreasing"
        chosen[13, f"Endothelial ({sign}) {r['region']}"].add(r["gene"])
    return chosen


def compute():
    d = meta("aging_coronal")
    genes = list(d["genes"])
    retained = {r["gene"] for r in read("gene_age")}
    assert len(retained) == 220 and len(genes) == 300
    categories, names = annotations(genes)
    chosen = sets(d)
    terms = sorted(categories)
    output = {}
    families = []
    for (number, sheet), group in sorted(chosen.items()):
        panel = retained if number in (8, 9) else set(genes)
        annotated = panel & categories["GO:0008150"]
        hits = group & annotated
        sizes = np.array([len(categories[t] & annotated) for t in terms])
        found = np.array([len(categories[t] & hits) for t in terms])
        N = len(annotated)
        n = len(hits)
        unique, ids = np.unique(np.stack([sizes, found], axis=1), axis=0, return_inverse=True)
        p = hypergeom.sf(unique[:, 1] - 1, N, n, unique[:, 0])[ids]
        # Store compact count pairs with multiplicities for the separate R replay.
        for (total, overlap), mult in zip(unique, np.bincount(ids, minlength=len(unique))):
            if total > 0:
                families.append(
                    dict(
                        table=number,
                        sheet=sheet,
                        background=N,
                        selected=n,
                        annotated=total,
                        significant=overlap,
                        multiplicity=mult,
                    )
                )
        eligible = np.flatnonzero((sizes > 0) & (p < 0.05))
        results = {}
        for i in eligible:
            t = terms[i]
            results[t] = dict(
                table=number,
                sheet=sheet,
                term_id=t,
                term=names[t],
                background=N,
                selected=n,
                annotated=sizes[i],
                significant=found[i],
                expected=sizes[i] * n / N,
                p=p[i],
                genes=" ".join(sorted(categories[t] & hits)),
            )
        output[number, sheet] = (
            dict(
                table=number,
                sheet=sheet,
                background=N,
                selected=n,
                no_bp=" ".join(sorted(group - annotated)),
                tested=int((sizes > 0).sum()),
            ),
            results,
        )
    save("go_families", families)
    save("go_recalculated", [row for _, results in output.values() for row in results.values()])
    return output


def compare(output):
    checks = []
    delta = []
    with zipfile.ZipFile(ROOT / "supp.zip") as z:
        for i in (8, 9, 11, 13):
            path = next(a for a in z.namelist() if f"TableS{i}_" in a)
            book = openpyxl.load_workbook(io.BytesIO(z.read(path)), data_only=True, read_only=True)
            assert set(book.sheetnames) == {s for k, s in output if i == k}
            for sheet in book.worksheets:
                record, observed = output[i, sheet.title]
                rows = list(sheet.values)[1:]
                refs = {r[0]: r for r in rows}
                assert len(refs) == len(rows)
                same = 0
                for t in sorted(set(refs) | set(observed)):
                    r = refs.get(t)
                    calc = observed.get(t)
                    issues = []
                    if not r:
                        issues.append("extra")
                    elif not calc:
                        issues.append("missing")
                    else:
                        _, label, A, k, E, F, overlap = r
                        if calc["term"] != label:
                            issues.append("label")
                        if calc["annotated"] != A or calc["significant"] != k:
                            issues.append("counts")
                        if abs(calc["expected"] - E) > 0.005000001:
                            issues.append("expected")
                        if (
                            abs(calc["p"] - float(F))
                            > 0.5 * 10 ** (-len(F.split(".")[1])) + 1.0e-12
                        ):
                            issues.append("p")
                        if set(calc["genes"].split()) != set(overlap.split()):
                            issues.append("genes")
                    if not issues:
                        same += 1
                    else:
                        delta.append(
                            dict(
                                table=i,
                                sheet=sheet.title,
                                term_id=t,
                                reason=" ".join(issues),
                                reported_p=r[5] if r else "",
                                recalculated_p=calc["p"] if calc else "",
                                reported_genes=r[6] if r else "",
                                recalculated_genes=calc["genes"] if calc else "",
                            )
                        )
                checks.append(
                    dict(
                        **record,
                        reported=len(rows),
                        recalculated=len(observed),
                        matched_terms=len(set(refs) & set(observed)),
                        all_fields_match=same,
                    )
                )
            sub = [r for r in checks if r["table"] == i]
            print(
                i,
                {
                    k: sum(r[k] for r in sub)
                    for k in (
                        "tested",
                        "reported",
                        "recalculated",
                        "matched_terms",
                        "all_fields_match",
                    )
                },
            )
    save("go_reconstruction", checks)
    if delta:
        save("go_differences", delta)
    else:
        (OUT / "go_differences.csv").write_text(
            "table,sheet,term_id,reason,reported_p,recalculated_p,reported_genes,recalculated_genes\n",
            encoding="utf-8",
        )
    print("Differences", len(delta))


if __name__ == "__main__":
    compare(compute())
