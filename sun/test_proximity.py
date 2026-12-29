"""Offline checks for Figure 4 proximity matching and effect sizes."""

import unittest

import numpy as np
from matching import farthest, near_far, select_groups, shuffle_positions
from proximity import center_predictions, comparisons, statistics
from scipy.stats import ttest_ind


class MatchingTests(unittest.TestCase):
    def test_strict_cutoff_and_distant_controls(self):
        near, far = select_groups(np.array([1.0, 2.0, 3.0, 5.0, 4.0]), 2.0)
        np.testing.assert_array_equal(near, [0])
        np.testing.assert_array_equal(far, [3])

    def test_empty_and_insufficient_pools_are_distinct(self):
        # A small nonempty pool drops the stratum. An empty pool keeps the near cells.
        a, b = select_groups(np.array([1.0, 2.0, 9.0]), 3.0)
        self.assertEqual((len(a), len(b)), (0, 0))
        a, b = select_groups(np.array([1.0, 2.0]), 3.0)
        self.assertEqual((len(a), len(b)), (2, 0))

    def test_tied_distances(self):
        x = np.array([9.0, 2.0, 3.0, 1.0, 9.0, 8.0, 8.0, 8.0, 2.0, 2.0, 3.0, 0.0])
        for n in range(1, len(x) + 1):
            ids = farthest(x, n)
            self.assertEqual(len(set(ids)), n)
            np.testing.assert_array_equal(np.sort(x[ids]), np.sort(x)[-n:])
        self.assertEqual(farthest(x, 1)[0], 4)

    def test_exclude_self_and_other_mice(self):
        points = np.array([[0.0], [1.0], [9.0], [8.95], [20.0], [30.0]])
        blocks = [(i, i + 3, [np.arange(3)], [(0, np.arange(3))]) for i in [0, 3]]
        data = (points, np.zeros(6, dtype=int), ["NSC"], ["A"], blocks)
        # Mouse 1 has two close cells but only one far cell. Mouse 2 has none close.
        # Each cell would be near itself if the zero-distance hit were retained.
        np.testing.assert_array_equal(near_far(data, [1.5]), np.zeros((1, 6)))

    def test_shuffle_preserves_subregions(self):
        xy = np.arange(24).reshape(12, 2)
        areas = [np.arange(0, 12, 2), np.arange(1, 12, 2)]
        result = shuffle_positions(xy, areas, 444)
        self.assertFalse(np.array_equal(result, xy))
        for ix in areas:
            self.assertCountEqual(result[ix].tolist(), xy[ix].tolist())
        np.testing.assert_array_equal(result, shuffle_positions(xy, areas, 444))


class ProximityTests(unittest.TestCase):
    def test_center_within_mouse_and_type(self):
        ages = np.array([3.0, 90.0, 5.0, 20.0, 10.0, 14.0])
        types = np.array([0, 1, 0, 0, 1, 1])
        blocks = [(0, 3, None, None), (3, 6, None, None)]
        z = center_predictions(ages, types, blocks)
        np.testing.assert_allclose(z, [-1.0, 0.0, 1.0, 0.0, -2.0, 2.0])

    def test_different_denominators_for_test_and_effect(self):
        a, b = np.arange(51.0), np.arange(53.0) + 2
        t, p, e = statistics(a, b)
        np.testing.assert_allclose([t, p], ttest_ind(a, b, equal_var=True))
        pooled = np.sqrt(np.mean(np.r_[a - a.mean(), b - b.mean()] ** 2))
        self.assertAlmostEqual(e, (a.mean() - b.mean()) / pooled)
        self.assertTrue(np.isnan(statistics(a[:50], b)[2]))

    def test_omit_unavailable_effects_from_means(self):
        labels = np.array([np.tile(np.repeat([1, -1], 51), 2), np.zeros(204)])
        labels[0, 102] = 0
        scores = np.tile(np.arange(102.0), 2)
        cell = np.repeat([0, 1], 102)
        rows, means = comparisons(
            labels, scores, cell, ["NSC", "Neuroblast"], ["NSC", "Neuroblast"]
        )
        self.assertIsNone(rows[1]["effect"])
        self.assertAlmostEqual(means["NSC"], rows[0]["effect"])
        self.assertTrue(np.isnan(means["Neuroblast"]))


if __name__ == "__main__":
    unittest.main()
