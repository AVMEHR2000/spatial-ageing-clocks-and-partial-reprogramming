"""Tests for section labels, the proximity statistic and the published benchmarks."""

import unittest
from itertools import product
from pathlib import Path

import numpy as np
from allen_proximity import TYPES, assign, center, effects, groups, membership, nearest
from check import read

RESULTS = Path(__file__).resolve().parent / "results"


def scenario(r):
    return r["prediction"], r["centering"], r["matching"]


class Methods(unittest.TestCase):
    def test_center_within_section_and_type(self):
        cell = np.array([0, 0, 1, 0, 0])
        group = np.array([0, 0, 0, 1, 1])
        values = np.array([5.0, 7.0, 2.0, 20.0, 26.0])
        np.testing.assert_allclose(center(values, cell, group), [-1, 1, 0, -3, 3])
        values[0] = np.nan
        with self.assertRaises(ValueError):
            center(values, cell, group)

    def test_second_neighbor_for_self(self):
        d, ix = nearest(np.array([[0, 0], [1, 0], [4, 0]]), np.array([0, 2]))
        np.testing.assert_array_equal(d, [4, 1, 4])
        np.testing.assert_array_equal(ix, [2, 0, 0])

    def test_near_target_in_different_cohort(self):
        source = list(TYPES).index("T cell")
        data = {
            "cell": np.array([0, 0, source, source]),
            "xy": np.array([[1, 0], [5, 0], [0, 0], [20, 0]]),
            "donor_id": np.repeat("12", 4),
            "slice": np.zeros(4, int),
            "region": np.repeat("r", 4),
            "lps": np.array([False, False, True, True]),
        }
        shared, separate = [
            assign(data, groups(data, k), {"r": 2.0}) for k in ("shared", "separate")
        ]
        np.testing.assert_array_equal(shared[0][source], [1, -1, 0, 0])
        self.assertTrue(shared[1][source, 0])
        self.assertFalse(separate[0].any())
        row = next(
            r
            for r in membership(data, shared, separate)
            if r["effector"] == "T cell" and r["target"] == "Astrocyte"
        )
        self.assertEqual((row["control_near_lps"], row["lost_far"], row["changed"]), (1, 1, 2))

    def test_strict_minimum_in_both_groups(self):
        values = np.arange(102)
        labels = np.zeros((len(TYPES), 102), int)
        labels[0, :51] = 1
        labels[0, 51:] = -1
        cell = np.zeros(len(values), int)
        self.assertAlmostEqual(
            effects(cell, labels, values)[0]["effect"], -51 / np.std(values[:51])
        )
        for i in [0, -1]:
            smaller = labels.copy()
            smaller[0, i] = 0
            self.assertIsNone(effects(cell, smaller, values)[0]["effect"])


class AllenTables(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.pairs = read(RESULTS, "allen_proximity_pairs")
        cls.means = read(RESULTS, "allen_proximity_means")

    def test_full_design_and_target_averages(self):
        self.assertEqual(len(self.pairs), 1100)
        self.assertEqual(len(self.means), 110)
        self.assertEqual(
            {scenario(r) for r in self.means if r["scope"] == "all"},
            set(product(["shared", "separate"], repeat=3)),
        )
        for r in self.means:
            sub = [
                q
                for q in self.pairs
                if q["scope"] == r["scope"]
                and scenario(q) == scenario(r)
                and q["effector"] == r["effector"]
            ]
            self.assertEqual({q["target"] for q in sub}, set(TYPES))
            vals = [float(q["effect"]) for q in sub if q["effect"]]
            self.assertEqual(len(vals), int(r["eligible_targets"]))
            self.assertAlmostEqual(np.mean(vals), float(r["mean_effect"]))

    def test_two_published_entries_and_source_rank(self):
        for scope, ref in [("all", 0.230523914416343), ("controls", 0.433785767302785)]:
            for k in ("shared", "separate"):
                match = k if scope == "all" else "separate"
                rows = [
                    r
                    for r in self.means
                    if r["scope"] == scope and scenario(r) == (k, match, match)
                ]
                top = max(rows, key=lambda r: float(r["mean_effect"]))
                self.assertEqual(top["effector"], "T cell")
                self.assertAlmostEqual(float(top["published"]), ref)
                if k == "shared":
                    self.assertLess(abs(float(top["mean_effect"]) - ref), 0.00002)

    def test_membership_accounting(self):
        rows = read(RESULTS, "allen_proximity_membership")
        self.assertEqual(len(rows), 100)
        for r in rows:
            for group in ("near", "far"):
                self.assertEqual(
                    int(r[group + "_shared"]) - int(r["lost_" + group]) + int(r["gained_" + group]),
                    int(r[group + "_separate"]),
                )
            self.assertEqual(
                int(r["near_cross_cohort"]), int(r["control_near_lps"]) + int(r["lps_near_control"])
            )
        t = [r for r in rows if r["effector"] == "T cell"]
        self.assertEqual(
            [
                sum(int(r[k]) for r in t)
                for k in ("near_shared", "near_separate", "near_cross_cohort")
            ],
            [1091, 1059, 32],
        )

    def test_directions_in_matched_pairs(self):
        def eligible(k):
            return {
                (r["effector"], r["target"]): float(r["effect"])
                for r in self.pairs
                if r["scope"] == "all" and scenario(r) == (k,) * 3 and r["effect"]
            }

        a, b = eligible("shared"), eligible("separate")
        self.assertEqual(a.keys(), b.keys())
        self.assertEqual(len(a), 88)
        flips = [k for k in a if a[k] * b[k] < 0]
        self.assertEqual(len(flips), 7)
        self.assertIn(("Neuron-MSN", "Pericyte"), flips)
        self.assertTrue(all(source != "T cell" for source, _ in flips))

    def test_omissions_keep_cohort_in_donor_key(self):
        rows = read(RESULTS, "allen_proximity_omissions")
        self.assertEqual(len(rows), 33)
        for scope, n, k in [("all", 20, 6), ("controls", 12, 3)]:
            sub = [r for r in rows if r["scope"] == scope and r["cohort"] != "both"]
            self.assertEqual(len({(r["cohort"], r["donor"]) for r in sub}), n)
            stable = set.intersection(*(set(r["targets"].split("|")) for r in sub))
            self.assertEqual(len(stable), k)
            for r in sub:
                self.assertEqual(stable, set(r["stable_targets"].split("|")))
                self.assertGreater(float(r["mean_effect"]), 0)
                self.assertGreater(float(r["stable_mean"]), 0)
                if scope == "all":
                    self.assertLess(float(r["pericyte_near_msn"]), 0)


if __name__ == "__main__":
    unittest.main()
