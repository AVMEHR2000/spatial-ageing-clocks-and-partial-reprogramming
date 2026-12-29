"""Checks for the regional fits, spatial updates and intervention summaries."""

import unittest
from collections import Counter
from pathlib import Path

import numpy as np
from check import read
from intervention_regions import contrast
from prepare import smooth
from regional import metrics, pair_ids, predict_outside, zero_diagnostic
from sensitivity import SIZES, spatial_block


class ComputationTests(unittest.TestCase):
    def test_zero_diagnostic_does_not_change_fitted_values(self):
        y = np.array([3.0, 12.0, 20.0])
        fitted = y.copy()
        observed = metrics(y, fitted)
        zero = zero_diagnostic(y, fitted, np.array([25.0]))
        self.assertAlmostEqual(observed[0], 1.0)
        self.assertAlmostEqual(zero[1], 6.25)
        self.assertLess(zero[0], observed[0])
        np.testing.assert_array_equal(y, fitted)

    def test_smoothing_shortcut_matches_original(self):
        rng = np.random.default_rng(2107)
        xy = rng.normal(size=(520, 2))
        x = rng.poisson(0.06, size=(520, 24)).astype(float)
        for k in [5, 20, 40]:
            expected, _ = smooth(x, xy, k)
            np.testing.assert_allclose(spatial_block(x, xy, k), expected, rtol=0, atol=1e-12)

    def test_prediction_with_intercept_and_early_stopping(self):
        rng = np.random.default_rng(40)
        xy = rng.normal(size=(510, 2))
        coef = rng.normal(size=18)
        for x in [np.ones((510, 16)), rng.poisson(0.08, size=(510, 16)).astype(float)]:
            z, _ = smooth(x, xy, 5)
            np.testing.assert_allclose(
                predict_outside(x, xy, coef), z @ coef[:-2] + coef[-1], atol=1e-10, rtol=0
            )

    def test_equal_ids_keep_test_mouse_out_of_training(self):
        pairs = pair_ids(["12", "1", "2"], ["2", "12", "1"])
        self.assertEqual([r["held_out_mouse"] for r in pairs], ["1", "12", "2"])
        self.assertTrue(all(r["same_id"] and not r["test_mouse_in_training"] for r in pairs))

    def test_position_shift_can_reuse_a_training_mouse(self):
        pairs = pair_ids(["1", "3", "4"], ["1", "2", "3", "4"])
        self.assertEqual([r["same_id"] for r in pairs], [True, False, False])
        self.assertEqual([r["test_mouse_in_training"] for r in pairs], [False, False, True])
        self.assertEqual(pairs[-1]["test_mouse"], "3")

    def test_threshold_applies_to_treated_cells_only(self):
        control = {"C": np.repeat(17.0, 43), "D": np.array([])}
        self.assertIsNone(contrast({"A": np.repeat(12.0, 49)}, control)["months"])
        result = contrast({"A": np.repeat(12.0, 50)}, control)
        self.assertEqual(result["months"], -5.0)
        self.assertEqual(result["control_mice"], 1)
        self.assertIsNone(contrast({"A": np.repeat(12.0, 50)}, {"C": np.array([])})["months"])

    def test_regional_median_pools_cells(self):
        a = {"A": np.repeat(10.0, 49), "B": np.array([60.0])}
        b = {"C": np.array([20.0, 20.0])}
        self.assertEqual(contrast(a, b)["months"], -10.0)


class OutputTests(unittest.TestCase):
    folder = Path(__file__).resolve().parent / "results"

    def test_all_neural_refits(self):
        rows = read(self.folder, "neural_validation")
        self.assertEqual(
            {(r["cell_type"], int(r["neighbours"])) for r in rows},
            {(ct, k) for ct in ["NSC", "Neuroblast"] for k in SIZES},
        )
        self.assertEqual(sum(int(r["held_out_mice"]) for r in rows), 320)
        for r in rows:
            self.assertLess(float(r["max_prediction_error_vs_direct_months"]), 1e-8)

    def test_disjoint_regional_accounting(self):
        total = {r["cell_type"]: int(r["cells"]) for r in read(self.folder, "clocks")}
        for r in read(self.folder, "regional_summary"):
            self.assertEqual(total[r["cell_type"]], int(r["on_cells"]) + int(r["unscored_cells"]))
            if not int(r["unscored_cells"]):
                self.assertAlmostEqual(float(r["on_r"]), float(r["zero_diagnostic_r"]))

    def test_all_sizes_and_baseline(self):
        baseline = {
            r["cell_type"]: r for r in read(self.folder, "clocks") if r["method"] == "SpatialSmooth"
        }
        rows = read(self.folder, "sensitivity")
        self.assertEqual(
            Counter(int(r["neighbours"]) for r in rows), Counter({k: 14 for k in SIZES})
        )
        self.assertEqual(len({(r["cell_type"], r["neighbours"]) for r in rows}), 112)
        for r in rows:
            self.assertEqual(int(r["mice"]), 20)
            base = baseline[r["cell_type"]]
            self.assertEqual(base["cells"], r["cells"])
            if int(r["neighbours"]) == 20:
                self.assertAlmostEqual(float(r["r"]), float(base["r"]), places=8)
                self.assertAlmostEqual(float(r["mae_months"]), float(base["mae"]), places=8)

    def test_fold_audit_from_held_out_ids(self):
        folds = read(self.folder, "regional_folds")
        for r in read(self.folder, "regional_clocks"):
            group = [
                f
                for f in folds
                if (f["cell_type"], f["subregion"]) == (r["cell_type"], r["subregion"])
            ]
            training = {f["held_out_mouse"] for f in group}
            self.assertEqual(len(group), len(training))
            self.assertEqual(len(group), int(r["folds"]))
            self.assertEqual(sum(int(f["test_cells"]) for f in group), int(r["off_cells"]))
            for f in group:
                overlap = f["test_mouse"] in (training - {f["held_out_mouse"]})
                self.assertEqual(overlap, f["test_mouse_in_training"] == "True")
            self.assertEqual(
                sum(f["test_mouse_in_training"] == "True" for f in group), int(r["overlap_folds"])
            )

    def test_regional_integrity(self):
        rows = read(self.folder, "intervention_regions")
        self.assertEqual(Counter(r["panel"] for r in rows), {"3f": 56, "3g": 52})
        for row in rows:
            self.assertEqual(
                bool(row["months"]),
                int(row["treated_cells"]) >= 50 and int(row["control_cells"]) > 0,
            )
            for role in ["treated", "control"]:
                self.assertLessEqual(int(row[role + "_mice"]), 4)
                self.assertLessEqual(int(row[role + "_mice"]), int(row[role + "_cells"]))


if __name__ == "__main__":
    unittest.main()
