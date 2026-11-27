import unittest

from polymer_graphs import ROOT, np, parse_polymer, residue_distances


def atom(seq, xyz):
    return {"seq_id": seq, "xyz": np.array(xyz, dtype=float), "entity_id": "1",
            "auth_seq_id": str(seq), "residue": "ALA", "atom": "CA"}


class Distances(unittest.TestCase):
    def test_distinct_residue_pairs_and_order_statistics(self):
        chains = {"a": [atom(1, [0, 0, 0]), atom(1, [0, 1, 0]), atom(2, [0, 3, 0])],
                  "b": [atom(3, [2, 0, 0]), atom(4, [6, 0, 0])]}
        pairs, births = residue_distances(chains)
        expected = {}
        for a in chains["a"]:
            for b in chains["b"]:
                key = a["seq_id"], b["seq_id"]
                d = float(np.sqrt(sum((a["xyz"][i] - b["xyz"][i])**2 for i in range(3))))
                expected[key] = min(expected.get(key, float("inf")), d)
        observed = {(x["seq_id_a"], x["seq_id_b"]): x["minimum_distance"] for x in pairs}
        self.assertEqual(set(observed), set(expected))
        for key in expected:
            self.assertAlmostEqual(observed[key], expected[key], places=12)
        self.assertEqual(births[0]["residue_pairs_le8"], 4)
        self.assertAlmostEqual(births[0]["birth_k3"], sorted(expected.values())[2])
        self.assertEqual(births[0]["birth_k5"], "")

    def test_rigid_motion_and_chain_labels(self):
        rng = np.random.default_rng(342)
        chains = {"z": [atom(i, rng.normal(size=3)) for i in range(7)],
                  "a": [atom(i, rng.normal(size=3) + [4, 0, 0]) for i in range(9)]}
        rotation, _ = np.linalg.qr(rng.normal(size=(3, 3)))
        other = {"x": [{**a, "xyz": a["xyz"] @ rotation + [11, 7, 3]} for a in chains["z"]],
                 "y": [{**a, "xyz": a["xyz"] @ rotation + [11, 7, 3]} for a in chains["a"]]}
        one, _ = residue_distances(chains)
        two, _ = residue_distances(other)
        np.testing.assert_allclose(sorted(x["minimum_distance"] for x in one), sorted(x["minimum_distance"] for x in two), atol=1e-12)

    def test_free_tryptophan_is_not_polymer(self):
        path = ROOT / "raw/assemblies/3ZZL-assembly1.cif.gz"
        if not path.exists():
            self.skipTest("pilot coordinates absent")
        chains, residues, report = parse_polymer(path)
        self.assertEqual(len(chains), 12)
        self.assertTrue(all(c["observed_residues"] == 70 for c in report["chains"]))
        self.assertGreater(report["nonpolymer_residue_counts"].get("TRP", 0), 0)
        self.assertEqual(len(residues), 840)
        pairs, births = residue_distances(chains)
        self.assertEqual(sum(x["residue_pairs_le5"] for x in births), 904)
        self.assertTrue(all(x["minimum_distance"] > 0 for x in pairs))


if __name__ == "__main__":
    unittest.main()
