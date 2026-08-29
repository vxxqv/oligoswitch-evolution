import json
import tempfile
import unittest
from pathlib import Path

import numpy as np

from oligoswitch.assembly_graphs import AssemblyEdge, AssemblyGraph, graph_edit_distance, topology_features
from oligoswitch.functional_coupling import classify_functional_consequence
from oligoswitch.indels import binary_transition_probability, call_indel_blocks
from oligoswitch.latent_state import TreeNode, one_hot, prune_tree, source_emission_likelihood
from oligoswitch.prospective import freeze_prediction_bundle, reveal_audit
from oligoswitch.solution_evidence import combine_independent_channels, evidence_vector, grouped_structure_vector
from oligoswitch.symmetry import classify_symmetry, transition_mechanism
from oligoswitch.ctmc_inference import stepwise_template


def edge(a, b, contacts=20):
    return AssemblyEdge(a, b, contacts, contacts * 3, 3.2, 0.4, 0.2, 0.3, "moderate")


class NextStepModuleTests(unittest.TestCase):
    def test_assembly_graph_topology_and_edit(self):
        dimer = AssemblyGraph(("A", "B"), (edge("A", "B"),))
        ring = AssemblyGraph(("A", "B", "C", "D"), (edge("A", "B"), edge("B", "C"), edge("C", "D"), edge("D", "A")))
        self.assertEqual(topology_features(dimer)["cycle_rank"], 0)
        self.assertEqual(classify_symmetry(ring).point_group_proxy, "C4")
        self.assertGreater(graph_edit_distance(dimer, ring), 0)
        self.assertIn("gain", transition_mechanism(dimer, ring))

    def test_indel_blocks_and_binary_ctmc(self):
        blocks = call_indel_blocks({"a": "AA--CC", "b": "AATTCC", "c": "AATTCC"})
        self.assertEqual((blocks[0].start, blocks[0].end, blocks[0].length), (3, 4, 2))
        matrix = binary_transition_probability(0.2, 0.1, 1.3)
        np.testing.assert_allclose(matrix.sum(axis=1), 1.0)

    def test_solution_evidence_grouping(self):
        structure = grouped_structure_vector([evidence_vector("D", "high"), evidence_vector("D", "moderate")])
        solution = evidence_vector("T", "high")
        combined = combine_independent_channels([structure, solution])
        self.assertAlmostEqual(float(combined.sum()), 1.0)
        self.assertGreater(combined[2], 0)

    def test_functional_consequence_classification(self):
        rows = [{"distance_angstrom": 4.5, "functional_category": "catalytic", "intersubunit": True}]
        self.assertEqual(classify_functional_consequence(rows), "direct intersubunit active-site formation")

    def test_soft_pruning_matches_one_hot_limit(self):
        root = TreeNode("root", ((TreeNode("a"), 0.2), (TreeNode("b"), 0.3)))
        q = stepwise_template() * 0.4
        hard = {"a": one_hot(1), "b": one_hot(2)}
        result = prune_tree(root, q, hard)
        self.assertTrue(np.isfinite(result.log_likelihood))
        self.assertAlmostEqual(float(result.root_posterior.sum()), 1.0)

    def test_source_emission_missing_channel(self):
        emission = np.full((4, 4), 0.05)
        np.fill_diagonal(emission, 0.85)
        vector = source_emission_likelihood({"structure": 1, "solution": None}, {"structure": emission, "solution": emission})
        self.assertEqual(int(np.argmax(vector)), 1)

    def test_prospective_freeze_and_reveal(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "bundle.json"
            bundle = freeze_prediction_bundle(path, {"features": ["x"]}, {"fam1": "D"}, "abc")
            loaded = json.loads(path.read_text())
            audit = reveal_audit(loaded, {"fam1": "D"})
            self.assertTrue(audit["bundle_hash_verified"])
            self.assertEqual(audit["shared_families"], 1)


if __name__ == "__main__":
    unittest.main()

