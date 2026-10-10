import hashlib
import json
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import workbench as w


class StatusTests(unittest.TestCase):
    def test_zero_is_pass(self):
        self.assertEqual(w.classify(0, "All 11 checks passed", "selftest"), "PASS")

    def test_skip_is_visible(self):
        self.assertEqual(w.classify(0, "11 passed, 2 skipped", "selftest"), "PASS_WITH_NOTICES")

    def test_zero_skips_is_pass(self):
        self.assertEqual(w.classify(0, "11 passed, 0 skipped", "selftest"), "PASS")

    def test_named_refusal(self):
        self.assertEqual(w.classify(4, "DATA GATE: Required bank not supplied", "data-gated"), "BLOCKED_DATA")

    def test_footer_cannot_hide_crash(self):
        output = "Traceback (most recent call last):\nValueError: broken\nREFUSED: bank absent"
        self.assertEqual(w.classify(4, output, "data-gated"), "FAILED")

    def test_arbitrary_exit_four_is_failed(self):
        self.assertEqual(w.classify(4, "Unexpected shutdown", "data-gated"), "FAILED")

    def test_zero_skip_does_not_hide_other_skip(self):
        self.assertEqual(w.classify(0, "stage one: 2 skipped; stage two: 0 skipped", "selftest"), "PASS_WITH_NOTICES")

    def test_crash_cannot_be_disguised_as_refusal(self):
        self.assertEqual(w.classify(4, "RuntimeError: broken arithmetic", "data-gated"), "FAILED")

    def test_empty_refusal_is_failed(self):
        self.assertEqual(w.classify(4, "\n", "data-gated"), "FAILED")

    def test_wrong_class_is_failed(self):
        self.assertEqual(w.classify(4, "No bank", "selftest"), "FAILED")

    def test_data_gated_crash_is_failed(self):
        self.assertEqual(w.classify(1, "AssertionError: mismatch", "data-gated"), "FAILED")

    def test_timeout_cannot_be_refusal(self):
        self.assertEqual(w.classify(-999, "No bank", "data-gated"), "TIMEOUT")


class IntegrityTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)
        (self.root / "vendor/demo").mkdir(parents=True)
        self.file = self.root / "vendor/demo/LICENSE"
        self.file.write_text("test license\n")
        w.atomic_json(self.root / "UPSTREAM.lock.json", {"snapshots": [{"path": "vendor/demo", "name": "demo", "files": {"LICENSE": hashlib.sha256(self.file.read_bytes()).hexdigest()}}]})

    def tearDown(self):
        self.temp.cleanup()

    def test_clean_snapshot(self):
        self.assertTrue(w.source_check(self.root)["ok"])

    def test_changed_license_is_detected(self):
        self.file.write_text("replaced license")
        self.assertFalse(w.source_check(self.root)["ok"])

    def test_missing_file_is_detected(self):
        self.file.unlink()
        self.assertFalse(w.source_check(self.root)["ok"])

    def test_extra_source_is_detected(self):
        (self.file.parent / "added.py").write_text("pass")
        self.assertFalse(w.source_check(self.root)["ok"])

    def test_symlink_cannot_replace_pinned_file(self):
        external = self.root / "outside"
        external.write_bytes(self.file.read_bytes())
        self.file.unlink()
        self.file.symlink_to(external)
        self.assertFalse(w.source_check(self.root)["ok"])

    def test_atomic_json_replacement(self):
        path = self.root / "report.json"
        w.atomic_json(path, {"status": "RUNNING"})
        w.atomic_json(path, {"status": "FAILED"})
        self.assertEqual(json.loads(path.read_text()), {"status": "FAILED"})


class DistributionTests(unittest.TestCase):
    def test_all_fifty_packages_present(self):
        entries = w.catalog()
        self.assertEqual(len(entries), 50)
        self.assertIn("cutbasis", entries)

    def test_all_six_snapshots_intact(self):
        self.assertTrue(w.source_check()["ok"])
        lock = json.loads((w.ROOT / "UPSTREAM.lock.json").read_text())
        self.assertEqual(len(lock["snapshots"]), 6)

    def test_missing_gp_is_dependency_not_data(self):
        with patch("workbench.shutil.which", return_value=None):
            spec = w.catalog()["frobenius-boundary"]
            row = w.battery("frobenius-boundary", spec, w.ROOT / "vendor", w.ROOT, 1)
        self.assertEqual(row["status"], "BLOCKED_DEPENDENCY")

    def test_remapped_pid_platform_is_blocked(self):
        with patch("workbench.proc_consistent", return_value=False):
            row = w.battery("seedling", w.catalog()["seedling"], w.ROOT / "vendor", w.ROOT, 1)
        self.assertEqual(row["status"], "BLOCKED_PLATFORM")

    @unittest.skipUnless(os.name == "posix", "POSIX scientific runner")
    def test_real_timeout_retains_log(self):
        with tempfile.TemporaryDirectory() as temp:
            logfile = Path(temp) / "run.log"
            rc, output, _ = w.command("printf 'started\\n'; sleep 10", temp, dict(os.environ), .05, logfile)
            self.assertEqual(rc, -999)
            self.assertIn("started", output)


if __name__ == "__main__":
    unittest.main()
