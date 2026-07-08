from __future__ import annotations

import unittest

import numpy as np

from oligoswitch.ctmc import equal_rates, transition_matrix, validate_rate_matrix


class CTMCTests(unittest.TestCase):
    def test_transition_matrix_is_stochastic(self) -> None:
        matrix = transition_matrix(equal_rates(4, 0.2), 1.7)
        self.assertTrue(np.all(matrix >= 0))
        self.assertTrue(np.allclose(matrix.sum(axis=1), 1.0))

    def test_invalid_rate_matrix_fails(self) -> None:
        with self.assertRaises(ValueError):
            validate_rate_matrix(np.array([[-1.0, 0.4], [0.2, -0.1]]))


if __name__ == "__main__":
    unittest.main()
