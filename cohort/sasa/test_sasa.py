import math
import unittest

from isolated_chain_sasa import np, surface


def carbon(position, x):
    return {"seq_id": position, "residue": "ALA", "atom": "CA", "xyz": np.array([x, 0.0, 0.0]),
            "occupancy": 1.0, "element": "C"}


class SurfaceChecks(unittest.TestCase):
    def test_isolated_atom_matches_sphere_area(self):
        values = surface([carbon(1, 0.0)], 200)
        self.assertAlmostEqual(values[1], 4 * math.pi * (1.7 + 1.4) ** 2, places=10)

    def test_equal_spheres_match_exposed_cap_area(self):
        radius, distance = 3.1, 4.0
        expected = 4 * math.pi * radius ** 2 + 2 * math.pi * radius * distance
        actual = sum(surface([carbon(1, 0.0), carbon(2, distance)], 960).values())
        self.assertLess(abs(actual - expected) / expected, 0.01)


if __name__ == "__main__":
    unittest.main()
