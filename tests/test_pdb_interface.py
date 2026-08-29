from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

from oligoswitch.interfaces import all_interfaces
from oligoswitch.pdbio import parse_pdb
from oligoswitch.qc import score_assembly


PDB_TEXT = """ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00 20.00           C
ATOM      2  CB  ALA A   1       1.000   0.000   0.000  1.00 20.00           C
ATOM      3  CA  VAL B   1       4.000   0.000   0.000  1.00 20.00           C
ATOM      4  CB  VAL B   1       3.000   0.000   0.000  1.00 20.00           C
END
"""


class PDBInterfaceTests(unittest.TestCase):
    def test_interface_is_detected(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "fixture.pdb"
            path.write_text(PDB_TEXT, encoding="ascii")
            atoms = parse_pdb(path)
            interfaces = all_interfaces(atoms, cutoff=5.0)
            self.assertEqual(len(interfaces), 1)
            self.assertGreater(interfaces[0].atom_contacts, 0)
            qc = score_assembly(
                atoms,
                interfaces,
                expected_chain_count=2,
                minimum_chain_length=1,
                minimum_interface_residues=1,
            )
            self.assertTrue(qc.pass_primary_qc)


if __name__ == "__main__":
    unittest.main()
