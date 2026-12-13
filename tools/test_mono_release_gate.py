#!/usr/bin/env python3
import hashlib
import json
import pathlib
import tempfile
import unittest
from audit_mono_release import IDS, evaluate, load

class GateTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = pathlib.Path(self.tmp.name)
        self.commit = "a" * 40
        self.registry = {"schema_version": 1, "requirements": [
            {"id": key, "implementation": "implemented", "audit": key + ".json"} for key in IDS]}
        raw = self.root / "raw.csv"
        raw.write_bytes(b"step,residual\n1,0\n")
        self.sha = hashlib.sha256(raw.read_bytes()).hexdigest()
        for key in IDS:
            self.write(key)

    def tearDown(self):
        self.tmp.cleanup()

    def write(self, key, **extra):
        data = {"schema_version": 1, "case_id": key, "source_commit": self.commit,
                "status": "pass", "raw_artifacts": [{"path": "raw.csv", "sha256": self.sha}]}
        data.update(extra)
        (self.root / (key + ".json")).write_text(json.dumps(data), encoding="utf-8")

    def status(self):
        return evaluate(self.registry, self.root, self.commit)["status"]

    def test_valid_fixture(self):
        self.assertEqual(self.status(), "pass")

    def test_stale_commit(self):
        self.write(IDS[0], source_commit="b" * 40)
        self.assertEqual(self.status(), "blocked")

    def test_changed_raw_hash(self):
        (self.root / "raw.csv").write_bytes(b"edited")
        self.assertEqual(self.status(), "blocked")

    def test_missing_audit(self):
        (self.root / (IDS[0] + ".json")).unlink()
        self.assertEqual(self.status(), "blocked")

    def test_implementation_blocker(self):
        self.registry["requirements"][0].update(implementation="partial", blocker="missing native derivative")
        self.assertEqual(self.status(), "blocked")

    def test_escape(self):
        self.write(IDS[0], raw_artifacts=[{"path": "../outside", "sha256": self.sha}])
        self.assertEqual(self.status(), "blocked")

    def test_duplicate_registry(self):
        self.registry["requirements"][-1]["id"] = IDS[0]
        with self.assertRaises(ValueError):
            self.status()

    def test_duplicate_json_key(self):
        path = self.root / "duplicate.json"
        path.write_text('{"status":"fail","status":"pass"}', encoding="utf-8")
        with self.assertRaises(ValueError):
            load(path)

if __name__ == "__main__":
    unittest.main()
