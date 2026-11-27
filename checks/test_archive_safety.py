from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from reproduce import safe_target


class ArchiveSafety(unittest.TestCase):
    def test_rejects_path_traversal_and_windows_streams(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            for name in ['../outside', '/absolute', 'C:/outside', 'file:stream', 'a\\..\\outside']:
                with self.subTest(name=name), self.assertRaises(ValueError):
                    safe_target(root, name)
            self.assertEqual(safe_target(root, 'cohort/example.tsv'), root / 'cohort/example.tsv')


if __name__ == '__main__':
    unittest.main()
