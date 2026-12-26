import unittest

import numpy as np

from claderunner import calibrate, calibrated_llr, predict
from fragments import likelihoods
from placement import Tree


class MolecularTests(unittest.TestCase):
    def setUp(self):
        # Tree root, A, child of A, B. Two transversions support A.
        self.panel = np.array(
            [
                [101, 102, 103, 104, 105, 106, 107],
                [1, 1, 2, 3, 3, 3, 3],
                [0, 0, 1, 1, 2, 1, 0],
                [1, 1, 0, 0, 3, 3, 2],
            ]
        )
        self.tree = Tree(["root", "A", "A1", "B"], [0, 0, 1, 0], self.panel[1])

    def obs(self, j, b, bucket=0):
        return tuple(
            np.broadcast_to(np.array(x), (len(j),)).copy()
            for x in (j, b, 40, 40, 40, 40, bucket)
        )

    def test_exact_baseline_emissions_at_zero(self):
        z = self.obs(list(range(7)) * 4, np.repeat(range(4), 7))
        z[4][:] = np.arange(28)
        z[5][:] = np.arange(28)[::-1]
        np.testing.assert_allclose(
            calibrated_llr(z, self.panel, 0.0), likelihoods(z, self.panel), atol=1e-10
        )

    def test_only_disjoint_transversions(self):
        z = self.obs([0, 1, 2, 3, 4, 5, 6], [1, 1, 3, 3, 2, 3, 0])
        fit = calibrate(self.tree, self.panel, z, "A")
        self.assertEqual((fit.controls, fit.events), (2, 1))
        e = 1e-4
        eps = (1 - e) * e / 3 + e / 4
        c = (1 - e) * (1 - 4 * e / 3)
        d = 0.2 * np.exp(-20)
        self.assertAlmostEqual(fit.floor, ((0.5 - eps) / c - d) / (1 - d), places=11)
        self.assertEqual(calibrate(self.tree, self.panel, z, None).floor, 0)
        self.assertEqual(calibrate(self.tree, self.panel, z, "root").controls, 0)
        self.assertEqual(calibrate(self.tree, self.panel, z, "A1").controls, 2)

    def test_reserved_molecules_cannot_change_predictions_or_rate(self):
        z = self.obs([0, 1, 3, 4, 4], [1, 1, 3, 2, 0], [1, 19, 0, 12, 20])
        a = predict(self.tree, self.panel, z, 20)
        self.assertEqual(a[1].stable, "A")
        self.assertEqual(a[2].controls, 2)
        z[1][-1] = 2
        self.assertEqual(a, predict(self.tree, self.panel, z, 20))
        self.assertNotEqual(a[2], predict(self.tree, self.panel, z, 100)[2])

    def test_sparse_fallback_and_boundaries(self):
        for z in [
            self.obs([0], [1]),
            self.obs([0, 1], [1, 1]),
            self.obs([0, 1, 3], [1, 1, 1]),
            self.obs([0], [1], 90),
        ]:
            v5, baseline, fit = predict(self.tree, self.panel, z, 20)
            self.assertEqual(baseline, v5)
            self.assertEqual(fit.floor, 0.0)
        x = self.obs([3, 4], [3, 0])
        fit = calibrate(self.tree, self.panel, x, "A")
        self.assertGreater(fit.floor, 0.999)
        self.assertTrue(np.all(np.isfinite(calibrated_llr(x, self.panel, fit.floor))))

    def test_damage_is_directional_and_decays_from_the_fragment_end(self):
        # C/T site and a complementary G/A site. Vary only the end distances.
        panel = np.array([[10, 20], [1, 2], [1, 2], [3, 0]])
        z = self.obs([0, 0, 0, 1, 1, 1], [3, 3, 3, 0, 0, 0])
        z[4][:] = [0, 40, 40, 0, 40, 40]
        z[5][:] = [40, 0, 40, 40, 0, 40]
        for floor in (0., .02):
            w = calibrated_llr(z, panel, floor)
            self.assertLess(w[0], w[2])
            self.assertAlmostEqual(w[1], w[2])
            self.assertLess(w[4], w[5])
            self.assertAlmostEqual(w[3], w[5])
            self.assertAlmostEqual(w[0], w[4])

    def test_lower_support_for_unexpected_transitions(self):
        z = self.obs([5, 6], [3, 2])
        base = likelihoods(z, self.panel)
        w = calibrated_llr(z, self.panel, 0.02)
        self.assertLess(w[0], base[0])
        self.assertTrue(np.isfinite(w).all())
        with self.assertRaises(ValueError):
            calibrated_llr(z, self.panel, -0.01)


if __name__ == "__main__":
    unittest.main()
