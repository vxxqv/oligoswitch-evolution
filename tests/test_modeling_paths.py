from __future__ import annotations

import unittest

from oligoswitch.modeling import balanced_accuracy, leave_one_group_out, macro_f1
from oligoswitch.mutational_paths import sample_orders, score_order


class ModelingPathTests(unittest.TestCase):
    def test_group_folds_hold_out_whole_families(self) -> None:
        groups = ["a", "a", "b", "c"]
        folds = leave_one_group_out(groups)
        for fold in folds:
            self.assertTrue(all(groups[index] == fold.held_out_group for index in fold.test_indices))
            self.assertTrue(all(groups[index] != fold.held_out_group for index in fold.train_indices))

    def test_metrics(self) -> None:
        truth = ["M", "M", "D", "D"]
        prediction = ["M", "D", "D", "D"]
        self.assertAlmostEqual(balanced_accuracy(truth, prediction), 0.75)
        self.assertGreater(macro_f1(truth, prediction), 0.7)

    def test_exact_mutational_orders(self) -> None:
        orders = sample_orders(["A1V", "G2D", "L3F"], draws=10, seed=7)
        self.assertEqual(len(orders), 6)
        score = score_order(orders[0], lambda state: float(len(state)))
        self.assertEqual(score.cumulative_penalty, 6.0)


if __name__ == "__main__":
    unittest.main()
