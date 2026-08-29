import unittest

import numpy as np

from oligoswitch.ctmc_inference import (
    equal_rates_template,
    fit_scaled_template,
    simulate_branches,
    stationary_distribution,
    stepwise_template,
)


class CTMCInferenceTests(unittest.TestCase):
    def test_stationary_distribution(self):
        q = stepwise_template() * 0.5
        stationary = stationary_distribution(q)
        np.testing.assert_allclose(stationary @ q, np.zeros(4), atol=1e-10)
        self.assertAlmostEqual(float(stationary.sum()), 1.0)

    def test_correct_template_wins_simulation(self):
        q = stepwise_template() * 0.7
        observations = simulate_branches(q, 600, seed=19)
        correct = fit_scaled_template("stepwise", stepwise_template(), observations, iterations=45)
        wrong = fit_scaled_template("ER", equal_rates_template(), observations, iterations=45)
        self.assertLess(correct.aicc, wrong.aicc)
        self.assertAlmostEqual(correct.scale, 0.7, delta=0.2)


if __name__ == "__main__":
    unittest.main()
