import unittest

import numpy as np

from oligoswitch.ctmc_inference import stepwise_template
from oligoswitch.stochastic_mapping import sample_conditional_map, summarize_maps


class StochasticMappingTests(unittest.TestCase):
    def test_endpoint_and_dwell_invariants(self):
        generator = np.random.default_rng(7)
        mapping = sample_conditional_map(stepwise_template(), 1.2, 1, 2, generator)
        self.assertEqual(mapping.start_state, 1)
        self.assertEqual(mapping.end_state, 2)
        self.assertAlmostEqual(sum(mapping.dwell_times), 1.2, places=10)
        self.assertTrue(all(0 <= change.time <= 1.2 for change in mapping.changes))

    def test_map_summary_shapes(self):
        generator = np.random.default_rng(8)
        maps = [sample_conditional_map(stepwise_template(), 0.8, 0, 1, generator) for _ in range(100)]
        summary = summarize_maps(maps, 4)
        self.assertEqual(summary["mean_transition_counts"].shape, (4, 4))
        self.assertEqual(summary["mean_dwell_times"].shape, (4,))


if __name__ == "__main__":
    unittest.main()
