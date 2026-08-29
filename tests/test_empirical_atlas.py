import unittest

import numpy as np

from oligoswitch.empirical_atlas import pairwise_sequence_identity, principal_coordinates


class EmpiricalAtlasTests(unittest.TestCase):
    def test_pairwise_sequence_identity_is_symmetric(self):
        matrix = pairwise_sequence_identity(["AAAA", "AAAT", "TTTT"])
        self.assertTrue(np.allclose(matrix, matrix.T))
        self.assertTrue(np.allclose(np.diag(matrix), 1.0))
        self.assertGreater(matrix[0, 1], matrix[0, 2])

    def test_principal_coordinates_are_centered(self):
        coordinates, shares = principal_coordinates(np.array([[1, 2], [2, 4], [4, 1]], dtype=float))
        self.assertEqual(coordinates.shape, (3, 2))
        self.assertTrue(np.allclose(coordinates.mean(axis=0), 0.0))
        self.assertTrue(0.99 <= shares.sum() <= 1.01)
