"""Regression checks for independently retained audit checkpoints."""
import json
import sqlite3
from pathlib import Path
import sqlite3
import tempfile
import unittest

from axiomlab.anchors import create_anchor, verify_anchor
from axiomlab.core import InputError, canonical, digest
from axiomlab.store import Store

SPEC = {"tool": "integrate_polynomial", "coefficients": ["1"], "lower": "0", "upper": "1"}


class AnchorTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.db = Path(self.temp.name) / "run.sqlite3"
        self.anchor = Path(self.temp.name) / "checkpoint.json"
        self.store = Store(self.db)

    def tearDown(self):
        self.temp.cleanup()

    def test_empty_history_refused(self):
        with self.assertRaises(InputError):
            create_anchor(self.db, self.anchor)

    def test_append_only_history_preserves_anchor(self):
        self.store.create(SPEC)
        first = create_anchor(self.db, self.anchor)
        self.assertEqual(first["sequence"], 1)
        self.assertTrue(verify_anchor(self.db, self.anchor)["verified"])
        self.store.create(SPEC)
        result = verify_anchor(self.db, self.anchor)
        self.assertTrue(result["verified"])
        self.assertEqual(result["events"], 2)
        with self.assertRaises(FileExistsError):
            create_anchor(self.db, self.anchor)

    def test_rewritten_chain_rejected_even_if_local_audit_passes(self):
        self.store.create(SPEC)
        create_anchor(self.db, self.anchor)
        # An attacker with full database write access can forge a new chain.
        with self.store.connect() as conn:
            row = conn.execute("SELECT * FROM events WHERE seq=1").fetchone()
            changed = {"request": {"tool": "fake"}, "policy": {}}
            changed["input_sha256"] = digest(changed["request"])
            changed["policy_sha256"] = digest(changed["policy"])
            body = {"run_id": row["run_id"], "timestamp": row["timestamp"], "kind": row["kind"],
                    "payload": changed, "previous_hash": row["previous_hash"]}
            conn.execute("UPDATE events SET payload=?, hash=? WHERE seq=1", (canonical(changed), digest(body)))
            conn.execute("UPDATE runs SET request=? WHERE id=?", (canonical(changed["request"]), row["run_id"]))
        self.assertTrue(self.store.audit()["ok"])
        result = verify_anchor(self.db, self.anchor)
        self.assertFalse(result["verified"])
        self.assertEqual(result["reason"], "Anchored history differs.")

    def test_truncation_rejected(self):
        self.store.create(SPEC)
        self.store.create(SPEC)
        create_anchor(self.db, self.anchor)
        with self.store.connect() as conn:
            conn.execute("DELETE FROM events WHERE seq=2")
            conn.execute("DELETE FROM runs WHERE id NOT IN (SELECT run_id FROM events)")
        self.assertTrue(self.store.audit()["ok"])
        self.assertFalse(verify_anchor(self.db, self.anchor)["verified"])

    def test_existing_database_required(self):
        self.store.create(SPEC)
        create_anchor(self.db, self.anchor)
        missing = Path(self.temp.name) / "missing.db"
        with self.assertRaises(InputError):
            create_anchor(missing, Path(self.temp.name) / "other-anchor.json")
        with self.assertRaises(InputError):
            verify_anchor(missing, self.anchor)

    def test_snapshot_prevents_concurrent_sqlite_writes(self):
        from unittest.mock import patch
        original = Store.audit

        def blocked_writer(store):
            # Called after create_anchor or verify_anchor has reserved the writer.
            writer = sqlite3.connect(self.db, timeout=0.05)
            try:
                with self.assertRaises(sqlite3.OperationalError):
                    writer.execute("BEGIN IMMEDIATE")
            finally:
                writer.close()
            return original(store)

        self.store.create(SPEC)
        with patch.object(Store, "audit", blocked_writer):
            create_anchor(self.db, self.anchor)
            self.assertTrue(verify_anchor(self.db, self.anchor)["verified"])

    def test_bad_anchor_inputs(self):
        self.store.create(SPEC)
        create_anchor(self.db, self.anchor)
        valid = json.loads(self.anchor.read_text())
        bad = [
            '{"format":"axiomlab-audit-anchor-v1","sequence":1,"sequence":1,"head_sha256":"' + "a"*64 + '"}',
            '{"format":"unknown","sequence":1,"head_sha256":"' + "a"*64 + '"}',
            json.dumps({**valid, "sequence": True}),
            json.dumps({**valid, "head_sha256": "garbage"}),
            "{" + " " * 9000 + "}",
        ]
        for data in bad:
            with self.subTest(data=data[:40]):
                self.anchor.write_text(data)
                with self.assertRaises(InputError):
                    verify_anchor(self.db, self.anchor)


if __name__ == "__main__":
    unittest.main()
