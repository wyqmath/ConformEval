import unittest
import numpy as np
from conformeval import analysis as a


class AnalysisTests(unittest.TestCase):
    def test_ridge_groups(self):
        x = np.arange(20).reshape(10, 2)
        g = np.arange(10)
        y = g.astype(float)
        val = g % 5
        pred, _, loss = a.ridge_probe(x, y, g, x[:2], [20, 21], val)
        self.assertEqual(len(loss), 7)
        self.assertLess(pred[0], pred[1])
        with self.assertRaisesRegex(ValueError, "overlapping"):
            a.ridge_probe(x, y, g, x[:2], [9, 20], val)
        with self.assertRaisesRegex(ValueError, "validation"):
            a.ridge_probe(x, y, g // 2, x[:2], [20, 21], val)
        with self.assertRaisesRegex(ValueError, "overlapping"):
            a.ridge_probe(x, y, g, x[:2], [" 1 ", "20"], val)
        inner = val[:, None] == (np.arange(5) + 1) % 5
        with self.assertRaisesRegex(ValueError, "test sample"):
            a.codnas_probe(x, y, g, val, np.ones_like(inner))
        with self.assertRaisesRegex(ValueError, "crosses"):
            a.codnas_probe(x, y, g // 2, val, inner)
        oof, models = a.codnas_probe(x, y, g, val, inner)
        self.assertEqual(len(models), 5)
        self.assertTrue(np.all(np.isfinite(oof)))

    def test_disjoint_replicates(self):
        x = np.arange(8.0)
        u = np.array([1, 4, 0, 2, 7, 5, 3, 6])
        self.assertAlmostEqual(
            a.thermal_response(x, u, u[::-1], x + u, x + u[::-1]), 1.0
        )
        with self.assertRaises(ValueError):
            a.rank_correlation(x, x, x)

    def test_core_windows(self):
        x = np.array([[0], [0], [1], [1], [0], [0]])

        def f(t):
            return t[0]

        self.assertAlmostEqual(
            a.occlusion_shift(x, dict(N=(1, 2), core=(3, 4), C=(5, 6)), f), 0.5
        )
        with self.assertRaisesRegex(ValueError, "overlapping"):
            a.occlusion_shift(x, dict(core=(3, 4), N=(2, 3)), f)

    def test_fold_switching(self):
        y = [0, 1, -1, 0]
        self.assertEqual(a.localization_auc(y, [0, 1, 1, 0], [1, 0, 1, 1]), 0.5)
        self.assertIsNone(a.localization_auc(y, [0, np.nan, 1, 0], [1, 0, 1, 1]))
        self.assertEqual(
            a.localization_auc(y, [0, 1, 1, 0], [0, 2, 1, 0], structural=True), 1
        )
        with self.assertRaises(ValueError):
            a.localization_auc([2, 0], [1, 0], [1, 0])
        self.assertEqual(a.attention_entropy([np.zeros((16, 16))]).sum(), 0)
        self.assertAlmostEqual(
            a.shared_preference(
                [1, 0.2, 0.4, 0],
                [8, 8, 13, 7],
                [8, 13, 8, 7],
                [6, 6, 6, 7],
                [6, 6, 6, 6],
                matched=True,
            ),
            0.7,
        )
        self.assertIsNone(
            a.shared_preference([1, 0.2, 0.4], [8, 8, 13], [8, 12, 8], [6] * 3, [6] * 3)
        )

    def test_single_frame(self):
        x = np.eye(3)
        self.assertAlmostEqual(a.fixed_tm(x + 10, x, 6), 0.5)
        self.assertEqual(a.ensemble_recovery([[3, 8], [9, 5]]), 0.5)
        self.assertAlmostEqual(a.mutagenesis(np.arange(20), 0)[1], 10)
        np.testing.assert_array_equal(a.patch_message([1, 2], [4, 3], [2, 1]), [3, 4])

    def test_within_site(self):
        pair = dict(
            sample_id="s",
            position_1based=2,
            alt_a="A",
            alt_b="F",
            a_more_stable=1,
            largest_threshold=0.5,
        )
        values = {("s", 2, "A"): 1, ("s", 2, "F"): 1}
        self.assertEqual(a.within_site([pair], values, {"s": "g"}), 0.5)
        with self.assertRaisesRegex(ValueError, "threshold"):
            a.within_site([dict(pair, largest_threshold="nan")], values, {"s": "g"})
        with self.assertRaisesRegex(ValueError, "duplicate"):
            a.within_site([pair, pair], values, {"s": "g"})

    def test_external_sites(self):
        self.assertAlmostEqual(
            a.site_transfer([0.25, 0.5, 0.75, 1], [0, 1, 1, 0], ["s"] * 4), 1
        )
        self.assertAlmostEqual(
            a.site_transfer(
                [0.25, 0.5, 0.75, 1], [1, 2, 3, 4], ["s"] * 4, continuous=True
            ),
            1,
        )
