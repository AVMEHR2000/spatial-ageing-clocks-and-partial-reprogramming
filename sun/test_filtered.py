"""Small numerical checks and regression tests for the filtered panel and source data."""

import json
import unittest
from pathlib import Path

import numpy as np
from audit import paired
from check import index, read
from filtered import match_counts, retained
from transfer import restrict_panel

HERE = Path(__file__).resolve().parent
SAVED = HERE / "results"


class PanelMethods(unittest.TestCase):
    def test_normalize_after_filtering(self):
        x = np.array([[8.0, 1.0, 3.0], [20.0, 0.0, 0.0], [8.0, 2.0, 6.0]])
        keep = np.array([False, True, True])
        observed = restrict_panel(x, keep)
        expected = np.log1p([[62.5, 187.5], [0.0, 0.0], [62.5, 187.5]])
        np.testing.assert_allclose(observed, expected)
        scaled = 250 * x / x.sum(axis=1, keepdims=True)
        np.testing.assert_allclose(restrict_panel(np.expm1(np.log1p(scaled)), keep), expected)

    def test_training_list_must_match_table(self):
        excluded = json.loads((HERE / "excluded_genes.json").read_text())
        self.assertEqual(len(excluded), 80)
        genes = np.array(["A", *excluded, "B"])
        keep = retained(genes, [("B",), ("A",)])
        self.assertEqual(genes[keep].tolist(), ["A", "B"])
        with self.assertRaises(ValueError):
            retained(genes, [("A",), ("C",)])

    def test_mice_are_matched_by_identifier(self):
        pairs = [("a", "far", 2), ("b", "near", 5), ("b", "far", 7), ("a", "near", 9)]
        x, y = paired(pairs, "near", "far")
        np.testing.assert_array_equal(x - y, [7, -2])
        for invalid in [pairs[:-1], pairs + [pairs[0]]]:
            with self.assertRaises(ValueError):
                paired(invalid, "near", "far")

    def test_proximity_groups_must_be_preserved(self):
        row = {"effector": "NSC", "target": "Neuroblast", "near": 18, "far": 15}
        with self.assertRaises(ValueError):
            match_counts([row], [dict(row, far=16)], [(None, "Neuroblast")])
        counts = [(None, "Neuroblast"), ('Number "Near" NSC', 18)]
        self.assertTrue(match_counts([row], [row.copy()], counts)[0]["S16_matches"])


class PanelResults(unittest.TestCase):
    def test_gene_correlations_and_panel_membership(self):
        rows = read(SAVED, "gene_age")
        self.assertEqual(len(index(rows, "gene", "cell_type")), 3960)
        self.assertLess(max(float(r["max_error"]) for r in rows), 1e-10)
        terms = {r["term"] for r in read(SAVED, "filtered_parameters")}
        self.assertEqual(terms, {r["gene"] for r in rows} | {"(intercept)"})
        self.assertEqual(len(terms), 221)

    def test_fold_coverage(self):
        clocks = read(SAVED, "filtered_clocks")
        self.assertEqual(len(clocks), 18)
        self.assertEqual(sum(int(r["cells"]) for r in clocks), 1453144)
        checks = read(SAVED, "filtered_validation")
        self.assertEqual({r["cell_type"] for r in checks}, {"NSC", "Neuroblast"})
        self.assertEqual(sum(int(r["held_out_mice"]) for r in checks), 40)
        for row in checks:
            self.assertLess(float(row["max_prediction_error_vs_direct_months"]), 1e-8)

    def test_interventions_compare_the_same_animals(self):
        columns = ("dataset", "group", "mouse", "cell_type")
        full = index(read(SAVED, "transfer_mice"), *columns)
        filtered = index(read(SAVED, "filtered_mice"), *columns)
        self.assertEqual(set(filtered), {k for k in full if k[0] in ("exercise", "reprogramming")})
        for key, row in filtered.items():
            self.assertEqual(row["cells"], full[key]["cells"])
        rows = read(SAVED, "filtered_contrasts")
        self.assertEqual(len(index(rows, "cell_type", "comparison")), 18)
        for row in rows:
            self.assertEqual(float(f"{float(row['months']):.3g}"), float(row["published"]))
            if row["comparison"] == "Old OSKM vs Old Control":
                self.assertEqual((row["mice1"], row["mice2"]), ("4", "4"))
                for a, b in [("low", "high"), ("paper_low", "paper_high")]:
                    self.assertLess(float(row[a]), 0)
                    self.assertGreater(float(row[b]), 0)

    def test_near_counts_and_target_means(self):
        rows = read(SAVED, "filtered_proximity")
        self.assertEqual(len(index(rows, "effector", "target")), 252)
        self.assertEqual(sum(bool(r["effect"]) for r in rows), 214)
        self.assertEqual(sum(r["S16_matches"] == "True" for r in rows), 28)
        summary = read(SAVED, "filtered_summary")
        for r in summary:
            effects = [
                float(p["effect"]) for p in rows if p["effector"] == r["effector"] and p["effect"]
            ]
            self.assertEqual(len(effects), int(r["targets"]))
            self.assertAlmostEqual(np.mean(effects), float(r["mean_220"]))
        order = sorted(summary, key=lambda r: -float(r["mean_220"]))
        self.assertEqual(
            [r["effector"] for r in order], json.loads((HERE / "figure_s7b.json").read_text())
        )

    def test_workbook_test_choice(self):
        rows = read(SAVED, "figure5_intensity")
        self.assertEqual(len(rows), 6)
        for r in rows:
            chosen = "paired_p" if r["panel"] == "5e" else "unpaired_p"
            self.assertEqual(r["p"], r[chosen])
            self.assertEqual(float(f"{float(r['p']):.2g}"), float(r["printed"]))
            if r["panel"] == "5e":
                self.assertNotEqual(float(f"{float(r['unpaired_p']):.2g}"), float(r["printed"]))

    def test_coverage_counts_exclude_unchecked_comparisons(self):
        checks = index(read(SAVED, "followup_checks"), "source")
        for label, n in [("S12 main", 98), ("S12 filtered", 38)]:
            row = checks[label,]
            self.assertEqual(int(row["unchecked"]), n)
            self.assertEqual(int(row["checked"]) + n, int(row["available"]))


if __name__ == "__main__":
    unittest.main()
