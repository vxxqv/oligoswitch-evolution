import math
import unittest

from analyze_conservation import aggregate, henikoff_statistics, np, protein_contrast


class WeightingChecks(unittest.TestCase):
    def test_redundant_sequences_receive_balanced_weights(self):
        records = [{"source_protein_id": str(i), "sequence": seq} for i, seq in enumerate(["A-", "A-", "C-"])]
        columns, weights, summary = henikoff_statistics(records)
        np.testing.assert_allclose([row["henikoff_weight"] for row in weights], [0.25, 0.25, 0.5])
        self.assertAlmostEqual(columns[0]["entropy_bits"], 1.0)
        self.assertTrue(math.isnan(columns[1]["entropy_bits"]))
        self.assertEqual(columns[1]["weighted_gap_fraction"], 1.0)
        self.assertAlmostEqual(summary["weight_sum"], 1.0)

    def test_gaps_receive_no_weight_credit(self):
        records = [{"source_protein_id": str(i), "sequence": seq} for i, seq in enumerate(["A-", "AA", "CC"])]
        columns, weights, _ = henikoff_statistics(records)
        np.testing.assert_allclose([row["henikoff_weight"] for row in weights], [0.125, 0.375, 0.5])
        self.assertAlmostEqual(columns[1]["weighted_gap_fraction"], 0.125)
        self.assertAlmostEqual(columns[1]["unweighted_nongap_occupancy"], 2 / 3)
        self.assertAlmostEqual(columns[1]["entropy_bits"], -(3 / 7) * math.log2(3 / 7) - (4 / 7) * math.log2(4 / 7))


class MatchingChecks(unittest.TestCase):
    def test_matching_excludes_other_amino_acids_bins_and_interfaces(self):
        assembly = {"pdb_id": "TEST", "family_id": "F1", "canonical_accession": "P1", "source_protein_id": "S1",
                    "unique_mapped_sequence_mismatches": "0", "subunits": "2"}
        values = [(1, True, "A", 0, 0.1), (2, False, "A", 0, 0.3), (3, False, "A", 0, 0.7),
                  (4, False, "G", 0, 2.0), (5, False, "A", 1, 5.0), (6, True, "G", 2, 0.7)]
        residues = [{"label_seq_id": pos, "canonical_position": pos, "is_interface": interface, "amino_acid": aa,
                     "sasa_bin": bin_id, "sasa_A2": 1.0, "entropy_bits": entropy, "base_eligible": True,
                     "unweighted_nongap_occupancy": 1.0, "weighted_gap_fraction": 0.0}
                    for pos, interface, aa, bin_id, entropy in values]
        summary = {"strict_mapping_eligible": "True", "identity_on_mapped_positions": "1.0"}
        protein, matched = protein_contrast(assembly, residues, {1, 6}, summary, "primary")
        self.assertEqual(matched[0]["control_label_seq_ids"], [2, 3])
        self.assertEqual(protein["matched_interface_residues"], 1)
        self.assertAlmostEqual(protein["mean_entropy_difference_bits"], -0.4)
        self.assertEqual(protein["matching_coverage_eligible"], 0.5)

    def test_families_receive_equal_weight(self):
        rows = [{"variant": "primary", "family_id": group, "status": "included_contrast",
                 "mean_entropy_difference_bits": difference, "mean_weighted_gap_difference": 0.0,
                 "matching_coverage_eligible": 1.0, "matched_interface_residues": 10,
                 "eligible_interface_residues": 10, "strict_msa_mapping": True}
                for group, difference in [("A", 1.0), ("A", 3.0), ("B", -4.0)]]
        _, summary, draws = aggregate(rows)
        self.assertEqual(summary[0]["equal_family_entropy_difference_bits"], -1.0)
        self.assertEqual(summary[0]["families_with_contrast"], 2)
        self.assertEqual(len(draws), 5000)
        self.assertEqual(draws, aggregate(rows)[2])


if __name__ == "__main__":
    unittest.main()
