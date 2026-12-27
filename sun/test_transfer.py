"""Check the transfer calculation and the resampling unit without downloading data."""

import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import h5py
import numpy as np
from transfer import coefficients, compare, control_offset, predict, resample


class TransferTests(unittest.TestCase):
    def setUp(self):
        self.rows = [
            {"term": "a", "NSC": "0.5"},
            {"term": "b", "NSC": "-1"},
            {"term": "(intercept)", "NSC": "7"},
        ]

    def test_gene_order_and_intercept(self):
        beta, intercept = coefficients(self.rows, ["b", "a"], ["NSC"])["NSC"]
        self.assertAlmostEqual(np.array([2, 8]) @ beta + intercept, 9.0)
        with self.assertRaises(ValueError):
            coefficients(self.rows, ["a", "a"], ["NSC"])
        with self.assertRaises(ValueError):
            coefficients(self.rows, ["a", "c"], ["NSC"])

    def test_offset_uses_distinct_ages(self):
        groups = np.array(["old_treatment"] * 3 + ["old_notreatment"] * 2)
        ages = np.array([21.3, 21.3, 23.3, 21.0, 23.0])
        self.assertAlmostEqual(control_offset("3e", groups, ages), 0.3)
        self.assertEqual(control_offset("3d", groups, ages), 0)

    def test_resample_keeps_every_cell_of_each_drawn_mouse(self):
        blocks = [np.array([1.0, 2.0, 3.0]), np.array([100.0])]
        draws = np.array([[1, 1], [2, 0], [1, 1], [0, 2]])
        np.testing.assert_array_equal(resample(blocks, draws), [2.5, 2.0, 2.5, 100.0])

    def test_pooled_median_and_sign(self):
        values = {
            ("old", "NSC"): {"A": np.array([2, 3, 4]), "B": np.array([20])},
            ("young", "NSC"): {"C": np.array([1]), "D": np.array([1])},
        }
        reference = [("2e", "sagittal", "Old vs Young", "NSC", 2.5, 0, 20)]
        result = compare(values, reference)[0]
        self.assertEqual(result["months"], 2.5)
        self.assertEqual(result["mice1"], 2)
        self.assertEqual(result["cells1"], 4)
        self.assertTrue(result["match_3sf"])
        self.assertEqual(result, compare(values, reference)[0])

    def test_exclude_training_mice_and_smooth_separately(self):
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / "toy.h5ad"
            with h5py.File(path, "w") as f:
                for name, levels, indices in [
                    ("mouse_id", ["A", "B"], [0, 0, 1, 1]),
                    ("celltype", ["NSC"], [0] * 4),
                    ("cohort", ["sagittal"], [0] * 4),
                ]:
                    f[f"obs/{name}/categories"] = np.array(levels, dtype="S")
                    f[f"obs/{name}/codes"] = indices
                f["var/_index"] = np.array(["a", "b"], dtype="S")
                f["obs/age"] = [5.0, 5.0, 21.0, 21.0]
                f["obs/volume"] = np.ones(4)
                f["obsm/spatial"] = np.arange(4).reshape(-1, 1)
                f["X"] = np.array([[1.0, 0.0], [1.0, 0.0], [0.0, 1.0], [0.0, 1.0]])
            with self.assertRaisesRegex(ValueError, "training cohort"):
                predict(path, "2e", ["NSC"], self.rows, {"A"})
            _, values = predict(path, "2e", ["NSC"], self.rows, {"C"})
            np.testing.assert_allclose(values["young", "NSC"]["A"], 7 + 0.5 * np.log1p(250))
            np.testing.assert_allclose(values["old", "NSC"]["B"], 7 - np.log1p(250))


if __name__ == "__main__":
    unittest.main()
