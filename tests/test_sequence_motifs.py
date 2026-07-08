import unittest

import numpy as np

from oligoswitch.sequence_motifs import (
    SequenceRecord,
    alignment_occupancy,
    discover_family_aware_motifs,
    state_information_profile,
    trim_alignment,
)


class SequenceMotifTests(unittest.TestCase):
    def test_alignment_qc(self):
        alignment = ["ACD-E", "ACDGE", "ACD-E", "ACDGE"]
        np.testing.assert_allclose(alignment_occupancy(alignment), [1, 1, 1, 0.5, 1])
        self.assertEqual(trim_alignment(alignment, 0.75), ["ACDE", "ACDE", "ACDE", "ACDE"])

    def test_state_information_localizes_implanted_position(self):
        alignment = ["AAAAWAAAA", "AAAAWAAAA", "AAAALAAAA", "AAAALAAAA"]
        profile = state_information_profile(alignment, ["T", "T", "D", "D"], "T")
        self.assertEqual(int(np.argmax(profile)), 4)

    def test_family_aware_motif_recovery(self):
        records = []
        for family in range(6):
            records.extend(
                [
                    SequenceRecord(f"F{family}T1", f"F{family}", "T", "AAAAGHIKAAAA"),
                    SequenceRecord(f"F{family}T2", f"F{family}", "T", "VVVVGHIKVVVV"),
                    SequenceRecord(f"F{family}D1", f"F{family}", "D", "AAAAPQRSAAAA"),
                    SequenceRecord(f"F{family}D2", f"F{family}", "D", "VVVVPQRSVVVV"),
                ]
            )
        results = discover_family_aware_motifs(
            records, "T", "D", width=4, permutations=199, seed=3, minimum_families=4
        )
        self.assertEqual(results[0].motif, "GHIK")
        self.assertGreater(results[0].paired_effect, 0.9)


if __name__ == "__main__":
    unittest.main()
