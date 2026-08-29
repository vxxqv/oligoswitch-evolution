import unittest

import numpy as np

from oligoswitch.prediction import (
    binary_metrics,
    cross_validated_predictions,
    fit_logistic,
    grouped_folds,
    predict_probability,
)


class PredictionTests(unittest.TestCase):
    def test_logistic_recovers_direction(self):
        generator = np.random.default_rng(3)
        x = generator.normal(size=(500, 2))
        p = 1 / (1 + np.exp(-(1.5 * x[:, 0] - 0.8 * x[:, 1])))
        y = (generator.random(500) < p).astype(int)
        fit = fit_logistic(x, y)
        self.assertGreater(fit.coefficients[0], 0)
        self.assertLess(fit.coefficients[1], 0)
        self.assertGreater(binary_metrics(y, predict_probability(fit, x))["roc_auc"], 0.75)

    def test_group_folds_do_not_leak(self):
        groups = [f"F{index // 3}" for index in range(30)]
        for train, test in grouped_folds(groups, fold_count=5, seed=2):
            self.assertFalse(set(np.array(groups)[train]) & set(np.array(groups)[test]))

    def test_cross_validated_predictions_complete(self):
        generator = np.random.default_rng(4)
        x = generator.normal(size=(100, 2))
        y = (x[:, 0] + generator.normal(0, 0.5, 100) > 0).astype(int)
        groups = [f"F{index // 5}" for index in range(100)]
        probability = cross_validated_predictions(x, y, groups, fold_count=5, seed=2)
        self.assertTrue(np.all((probability >= 0) & (probability <= 1)))


if __name__ == "__main__":
    unittest.main()
