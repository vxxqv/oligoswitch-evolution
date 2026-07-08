import unittest

import numpy as np

from oligoswitch.collective_variables import basin_minimum, intersubunit_distance, opening_angle
from oligoswitch.interface_networks import betweenness_centrality, degree_centrality, interface_hubs
from oligoswitch.statistics import benjamini_hochberg, expected_calibration_error


class StatisticsNetworksCollectiveTests(unittest.TestCase):
    def test_bh_is_monotone_in_rank_order(self):
        p = np.array([0.01, 0.04, 0.03, 0.2])
        q = benjamini_hochberg(p)
        order = np.argsort(p)
        self.assertTrue(np.all(np.diff(q[order]) >= -1e-12))

    def test_calibration_error(self):
        self.assertAlmostEqual(expected_calibration_error([0, 0, 1, 1], [0, 0, 1, 1]), 0.0)

    def test_interface_graph_centrality(self):
        edges = [("A", "B"), ("B", "C"), ("B", "D")]
        self.assertGreater(degree_centrality(edges)["B"], degree_centrality(edges)["A"])
        self.assertGreater(betweenness_centrality(edges)["B"], 0)
        self.assertIn("B", interface_hubs(edges, 0.5))

    def test_collective_variables(self):
        first = np.array([[0, 0, 0], [2, 0, 0]], dtype=float)
        second = np.array([[0, 3, 0], [2, 3, 0]], dtype=float)
        self.assertAlmostEqual(intersubunit_distance(first, second), 3.0)
        self.assertAlmostEqual(opening_angle([0, 0, 0], [1, 0, 0], [0, 1, 0]), 90.0)
        x_edges = np.array([0, 1, 2])
        y_edges = np.array([0, 1, 2])
        self.assertEqual(basin_minimum(x_edges, y_edges, np.array([[1, 2], [3, 0]])), (1.5, 1.5, 0.0))


if __name__ == "__main__":
    unittest.main()
