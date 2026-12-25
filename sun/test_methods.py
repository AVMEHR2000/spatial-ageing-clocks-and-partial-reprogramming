"""Small offline tests of the graph and regression calculations."""

import unittest

import numpy as np
from clocks import crossvalidate
from prepare import smooth, transition
from sklearn.linear_model import LassoCV
from sklearn.preprocessing import StandardScaler


class SmoothingTests(unittest.TestCase):
    def test_graph_orientation_and_self_loops(self):
        points = np.array([[0, 0], [1, 0], [3, 0]], float)
        # Query 2 selects point 1. Its expression enters row 1 in the study graph.
        expected = np.array([[0.5, 0.5, 0], [1 / 3, 1 / 3, 1 / 3], [0, 0, 1]])
        np.testing.assert_allclose(transition(points, 1).toarray(), expected)

    def test_small_neighbourhood(self):
        points = np.arange(4).reshape(-1, 1)
        x = np.array([[1.0], [2.0], [3.0], [4.0]])
        result, _ = smooth(x, points)
        np.testing.assert_allclose(result, 0.2 * x + 0.8 * x.mean(0))
        single, steps = smooth(x[:1], points[:1])
        np.testing.assert_array_equal(single, x[:1])
        self.assertEqual(steps, 0)


class ClockTests(unittest.TestCase):
    def setUp(self):
        rng = np.random.default_rng(42)
        self.ages = np.array([3, 5, 9, 13, 16, 19, 24, 31], float)
        self.x = []
        for i, age in enumerate(self.ages):
            x = rng.normal(size=(42 + 3 * i, 18))
            x[:, 0] += age / 10
            x[:, -1] = 0
            self.x.append(x)

    def test_reference_pipeline(self):
        folds = []
        for held, (coef, alpha, scaled) in crossvalidate(self.x, self.ages):
            folds.append(held)
            train = [i for i in range(len(self.x)) if i != held]
            x = np.vstack([self.x[i] for i in train])
            y = np.concatenate([np.repeat(self.ages[i], len(self.x[i])) for i in train])
            scaler = StandardScaler().fit(x)
            ref = LassoCV(alphas=20, cv=5, max_iter=10000).fit(scaler.transform(x), y)
            test = x if held is None else self.x[held]
            self.assertAlmostEqual(alpha, ref.alpha_, places=9)
            np.testing.assert_allclose(scaled, ref.coef_, atol=1e-8, rtol=0)
            np.testing.assert_allclose(
                test @ coef[:-2] + coef[-1], ref.predict(scaler.transform(test)), atol=1e-8, rtol=0
            )
        self.assertEqual(folds, list(range(len(self.x))) + [None])

    def test_held_out_animal_cannot_change_training(self):
        held = 2
        _, (before, alpha, _) = next(crossvalidate(self.x, self.ages, [held]))
        self.x[held] = self.x[held][:12] * 2 + 3
        self.ages[held] += 5
        _, (after, new_alpha, _) = next(crossvalidate(self.x, self.ages, [held]))
        self.assertAlmostEqual(alpha, new_alpha, places=9)
        np.testing.assert_allclose(before, after, rtol=0, atol=1e-8)


if __name__ == "__main__":
    unittest.main()
