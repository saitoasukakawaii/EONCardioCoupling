import tempfile
import unittest
from pathlib import Path

from check_coupled_evidence import check, digest, restart, verify_files


class Evidence(unittest.TestCase):
    def test_exact_input_set(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            path = root/'cells.csv'
            path.write_bytes(b'a'*1048576 + b'b')
            hashes = {path.name:digest(path)}
            verify_files(root, hashes, {path.name})
            with self.assertRaises(ValueError):
                verify_files(root, hashes, {path.name, 'faces.csv'})
            with self.assertRaises(ValueError):
                verify_files(root, dict(hashes, extra=''), {path.name})
            path.write_bytes(b'a'*1048576 + b'c')
            with self.assertRaisesRegex(ValueError, 'changed file'):
                verify_files(root, hashes, {path.name})

    def test_restart(self):
        hashes = {'seed-roundtrip.chk':'a', 'mid.chk':'b', 'mid-restored.chk':'b',
                  'full-final.chk':'c', 'replay-final.chk':'c'}
        restart(hashes, 'a')
        for name in hashes:
            with self.assertRaises(ValueError):
                restart({**hashes, name:'changed'}, 'a')
        with self.assertRaises(ValueError):
            restart({**hashes, 'full-final.chk':'b', 'replay-final.chk':'b'}, 'a')

    def test_scope(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            with self.assertRaisesRegex(ValueError, 'both downstream'):
                check(root, root)
            with self.assertRaisesRegex(ValueError, 'one directory'):
                check(root, root, root, True)
            (root/'solver.exit').write_text('124')
            with self.assertRaisesRegex(ValueError, 'solver failed'):
                check(root, short=True)


if __name__=='__main__':
    unittest.main()
