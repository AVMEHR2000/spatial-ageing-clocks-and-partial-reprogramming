"""Checks for Allen gene alignment, graph membership and prediction contrasts."""

import unittest
from pathlib import Path

import numpy as np
from allen_spage import project, pseudobulk
from check import index, read
from prepare import transition
from sklearn.preprocessing import normalize

from allen import contrast, edge_counts, match_symbols, partition, smooth_groups

RESULTS = Path(__file__).resolve().parent / "results"


class AllenMethods(unittest.TestCase):
    def test_map_by_ensembl_id_only(self):
        names = np.array(["Fcrl2", "Gene"])
        observed = match_symbols(np.array(["ENSMUSG00000015852", "b"]), names)
        self.assertEqual(observed.tolist(), ["Fcrls", "Gene"])
        self.assertEqual(names[0], "Fcrl2")
        with self.assertRaises(ValueError):
            match_symbols(np.array(["a", "b"]), names)
        with self.assertRaises(ValueError):
            match_symbols(np.array(["ENSMUSG00000015852", "b"]), np.array(["Fcrl2", "Fcrls"]))

    def test_pseudobulk_resets_for_each_mouse(self):
        x = np.arange(360).reshape(120, 3)
        values, state = pseudobulk(x)
        seeds = np.random.RandomState(444).randint(0, 1000000, 100)
        rng = np.random.RandomState(seeds[-1])
        np.testing.assert_array_equal(values[-1], x[rng.choice(np.arange(120), 20)].mean(axis=0))
        self.assertEqual(rng.rand(), state.rand())
        np.testing.assert_array_equal(pseudobulk(x)[0], values)

    def test_group_keys_and_cell_exposure(self):
        donor = np.array(["12", "12", "12", "12"])
        sl = np.array(["0", "0", "0", "1"])
        treated = np.array([False, True, True, True])
        self.assertEqual(partition(donor, sl, treated, "shared").tolist(), [0, 0, 0, 1])
        self.assertEqual(partition(donor, sl, treated, "separate").tolist(), [0, 1, 1, 2])
        self.assertEqual(partition(donor, sl, treated, "by_donor").tolist(), [0, 1, 1, 1])
        graph = transition(np.array([[0, 0], [1, 0], [2, 1], [2, 3]]), 20)
        counts = edge_counts(graph, treated, sl)
        self.assertEqual(
            counts,
            {
                "directed_edges": 12,
                "cross_slice": 6,
                "cross_cohort": 6,
                "receiving_cells": 4,
                "receiving_controls": 1,
            },
        )

    def test_separating_treatment_prevents_direct_spatial_mixing(self):
        data = {
            "xy": np.array([[0, 0], [1, 0], [2, 1], [2, 3]]),
            "age": np.repeat("24wk", 4),
            "donor_id": np.repeat("12", 4),
            "slice": np.repeat("0", 4),
            "lps": np.array([False, True, True, True]),
            "x": np.array([[0.0], [1.0], [2.0], [3.0]]),
        }
        separate, _ = smooth_groups(data, "separate", "test")
        combined, _ = smooth_groups(data, "shared", "test")
        self.assertEqual(separate[0, 0], 0)
        self.assertGreater(combined[0, 0], 0)

    def test_constant_imputation_cancels(self):
        x = np.arange(8, dtype=float)
        ages = np.array(["4wk", "24wk", "90wk", "90wk"] * 2)
        treated = np.repeat([False, True], 4)
        for label, expected in [
            ("Old vs Juvenile", 2.5),
            ("Young vs Juvenile", 1),
            ("LPS vs Control", 4),
        ]:
            for offset in (0, 15):
                self.assertEqual(contrast(x + offset, ages, treated, label), expected)

    def test_project_matches_explicit_gene_imputation(self):
        rng = np.random.RandomState(15)
        source = normalize(rng.randn(105, 6))
        query = normalize(rng.randn(14, 6))
        expression = rng.rand(len(source), 31)
        beta = rng.randn(expression.shape[1])
        imputed = []
        for point in query:
            dist = 1 - source @ point
            ids = np.argsort(dist)[:50]
            valid = ids[dist[ids] < 1]
            weights = (1 - dist[valid] / dist[valid].sum()) / (len(valid) - 1)
            imputed.append(weights @ expression[valid])
        np.testing.assert_allclose(
            project(source, query, expression @ beta, block_size=4),
            np.array(imputed) @ beta,
            atol=1e-12,
            rtol=0,
        )


class AllenResults(unittest.TestCase):
    def test_nuclei(self):
        rows = [r for r in read(RESULTS, "allen_nuclei") if r["sheet"] == "main"]
        self.assertEqual(len(index(rows, "cell_type", "variant")), 20)
        for variant, expected in [("identifier", 10), ("symbol", 3)]:
            selected = [r for r in rows if r["variant"] == variant]
            self.assertEqual(sum(r["match_3sf"] == "True" for r in selected), expected)

    def test_cohort_boundaries(self):
        rows = read(RESULTS, "allen_graphs")
        mixed = [r for r in rows if int(r["cross_cohort"])]
        self.assertEqual({r["variant"] for r in mixed}, {"shared"})
        self.assertEqual({r["donor"] for r in mixed}, {"MsBrainAgingSpatialDonor_12"})
        self.assertEqual({r["age"] for r in mixed}, {"24wk"})
        self.assertEqual({r["slice"] for r in mixed}, {"0", "1"})
        self.assertFalse(any(int(r["cross_slice"]) for r in rows if r["variant"] != "by_donor"))

    def test_overlapping_labels(self):
        rows = [
            r
            for r in read(RESULTS, "allen_graphs")
            if r["variant"] == "shared" and int(r["controls"]) and int(r["lps"])
        ]
        self.assertEqual(len(rows), 20)
        self.assertEqual(sum(int(r["controls"]) for r in rows), 30704)
        self.assertEqual(sum(int(r["receiving_controls"]) for r in rows), 23943)
        self.assertEqual(sum(int(r["cross_cohort"]) for r in rows), 460602)

    def test_metadata_alignment(self):
        data = index(read(RESULTS, "allen_metadata"), "file")
        self.assertEqual(data["allen_sn.h5ad",]["old_ENSMUSG00000015852"], "Fcrls")
        self.assertEqual(data["allen_sn.h5ad",]["current_ENSMUSG00000015852"], "Fcrl2")
        for name in ["allen.h5ad", "allen_lps.h5ad"]:
            row = data[name,]
            self.assertEqual(row["current_donor12_slices"], "0,1")
            for key in ["donor_id_unchanged", "section_unchanged", "xy_unchanged"]:
                self.assertEqual(row[key], "True")

    def test_mean_imputation_localizes_changes(self):
        rows = [r for r in read(RESULTS, "allen_spatial") if r["sheet"] == "mean"]
        for variant, expected in [("by_donor", 0), ("separate", 14), ("shared", 34)]:
            selected = [r for r in rows if r["variant"] == variant]
            self.assertEqual(len(selected), 34)
            self.assertEqual(sum(r["match_3sf"] == "True" for r in selected), expected)
            if variant == "separate":
                for r in selected:
                    self.assertEqual(r["match_3sf"] == "True", "Young" not in r["comparison"])

    def test_reproduction_at_displayed_precision(self):
        rows = read(RESULTS, "allen_spatial") + read(RESULTS, "allen_nuclei")
        selected = [r for r in rows if r["variant"] in {"identifier", "shared"}]
        self.assertEqual(len(index(selected, "assay", "sheet", "cell_type", "comparison")), 122)
        for sheet, n in [("main", 44), ("mean", 44), ("filtered", 34)]:
            group = [r for r in selected if r["sheet"] == sheet]
            self.assertEqual(len(group), n)
            for r in group:
                self.assertEqual(float(f"{float(r['months']):.3g}"), float(r["published"]))

    def test_changes_in_direction(self):
        rows = index(read(RESULTS, "allen_spatial"), "sheet", "cell_type", "comparison", "variant")
        changes = []
        for (sheet, name, label, variant), r in rows.items():
            if (
                variant == "shared"
                and float(r["months"]) * float(rows[sheet, name, label, "separate"]["months"]) < 0
            ):
                changes.append((sheet, name, label))
        self.assertEqual(changes, [("filtered", "T cell", "Young vs Juvenile")])

    def test_matched_comparisons(self):
        rows = read(RESULTS, "allen_spatial")
        lookup = index(rows, "sheet", "cell_type", "comparison", "variant")
        for r in rows:
            key = r["sheet"], r["cell_type"], r["comparison"]
            for variant in ["shared", "separate"]:
                self.assertEqual(r["published"], lookup[(*key, variant)]["published"])
            if r["sheet"] == "mean" and r["variant"] == "shared" and "Young" not in r["comparison"]:
                self.assertAlmostEqual(
                    float(r["months"]), float(lookup[(*key, "separate")]["months"])
                )
            self.assertAlmostEqual(float(r["months"]) - float(r["published"]), float(r["error"]))
            self.assertEqual(
                str(float(f"{float(r['months']):.3g}") == float(r["published"])), r["match_3sf"]
            )


if __name__ == "__main__":
    unittest.main()
