from __future__ import annotations

import unittest

import numpy as np

from oligoswitch.alignment import needleman_wunsch
from oligoswitch.geometry import kabsch


class AlignmentGeometryTests(unittest.TestCase):
    def test_identical_alignment(self) -> None:
        self.assertEqual(needleman_wunsch("ACDE", "ACDE"), [(0, 0), (1, 1), (2, 2), (3, 3)])

    def test_kabsch_recovers_rigid_transform(self) -> None:
        reference = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]])
        rotation = np.array([[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]])
        mobile = reference @ rotation.T + np.array([3.0, -2.0, 4.0])
        transform = kabsch(mobile, reference)
        fitted = mobile @ transform.rotation + transform.translation
        self.assertTrue(np.allclose(fitted, reference, atol=1e-10))
        self.assertLess(transform.rmsd, 1e-10)


if __name__ == "__main__":
    unittest.main()
