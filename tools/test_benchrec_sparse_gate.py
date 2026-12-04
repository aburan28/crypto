#!/usr/bin/env python3
"""Focused tests for the repo-local sparse benchmark pre-push gate."""
from __future__ import annotations

import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

BENCHREC = Path(__file__).with_name("benchrec.py")
SPARSE_GATE = Path(__file__).with_name("benchrec_sparse_gate.py")


class SparseGateTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)
        self.cmd("git", "init", "-qb", "main")
        self.cmd("git", "config", "user.name", "test")
        self.cmd("git", "config", "user.email", "test@example.invalid")
        (self.root / ".gitignore").write_text(".benchrec/\n")
        (self.root / "README.md").write_text("test\n")
        self.commit("init")

        old = self.root / "old"
        old.mkdir()
        self.old_raw = old / "raw.json"
        self.old_raw.write_text('{"value": 7}\n')
        report = old / "report.pdf"
        report.write_bytes(b"%PDF-1.4\n")
        entry = self.root / "benchmarks/20261204-old-run"
        entry.mkdir(parents=True)
        (entry / "README.md").write_text("old entry\n")
        (entry / "REPORT.pdf").write_bytes(b"%PDF-1.4\noriginal\n")
        unclaimed = self.root / "benchmarks/20261204-unclaimed-run"
        unclaimed.mkdir()
        (unclaimed / "REPORT.pdf").write_bytes(b"%PDF-1.4\noriginal\n")
        self.old_record = self.br("init", "--slug", "old-run", "--problem", "p:old",
                                  "--entry", "benchmarks/20261204-old-run").stdout.strip()
        self.br("run", self.old_record, "--", "true")
        self.br("add-raw", self.old_record, str(self.old_raw))
        self.br("metric", self.old_record, "--name", "count", "--value", "7", "--unit", "count")
        self.br("close", self.old_record, "--status", "measured", "--report", str(report),
                "--summary", "historical run")

        # Main's pre-existing archival debt is intentionally outside the
        # checkout and the shared full checker still rejects it.
        path = self.root / self.old_record
        data = json.loads(path.read_text())
        data["raw"][0]["uploaded"] = True
        archived = dict(data["raw"][0], path="archive/s3-only.json", uploaded=False)
        data["raw"].append(archived)
        path.write_text(json.dumps(data, indent=2, sort_keys=True) + "\n")
        self.br("report")
        self.commit("historical benchmark")
        self.cmd("git", "update-ref", "refs/remotes/origin/main", "HEAD")
        self.cmd("git", "switch", "-qc", "feature")
        self.cmd("git", "sparse-checkout", "set", "benchmarks/records", "benchmarks/progress")
        self.assertFalse(self.old_raw.exists())

    def tearDown(self):
        self.tmp.cleanup()

    def cmd(self, *argv, check=True):
        proc = subprocess.run(argv, cwd=self.root, capture_output=True, text=True)
        if check and proc.returncode:
            self.fail(f"{' '.join(map(str, argv))}\n{proc.stdout}\n{proc.stderr}")
        return proc

    def br(self, *argv, check=True):
        return self.cmd(sys.executable, str(BENCHREC), *argv, check=check)

    def gate(self, check=True):
        return self.cmd(sys.executable, str(SPARSE_GATE), check=check)

    def commit(self, message):
        self.cmd("git", "add", "-A")
        self.cmd("git", "commit", "-qm", message)

    def test_historical_debt_deferred_but_full_checker_and_progress_remain_strict(self):
        self.assertIn("OK (local only", self.gate().stdout)
        full = self.br("check", "--base", "origin/main", check=False)
        self.assertEqual(full.returncode, 1)
        self.assertIn("archive/s3-only.json is neither in Git", full.stdout)
        (self.root / "benchmarks/progress/progress.json").write_text("stale\n")
        stale = self.gate(check=False)
        self.assertEqual(stale.returncode, 1)
        self.assertIn("progress report is stale", stale.stdout)

    def test_new_record_missing_raw_and_unmatched_entry_reject(self):
        entry = self.root / "benchmarks/20261204-new-run"
        entry.mkdir()
        (entry / "README.md").write_text("new entry\n")
        fresh = self.br("init", "--slug", "new-run", "--problem", "p:new",
                        "--entry", "benchmarks/20261204-new-run").stdout.strip()
        new_raw = self.root / "new/raw.json"
        new_raw.parent.mkdir()
        new_raw.write_text('{"new": 1}\n')
        new_report = self.root / "new/report.pdf"
        new_report.write_bytes(b"%PDF-1.4\n")
        self.br("run", fresh, "--", "true")
        self.br("add-raw", fresh, str(new_raw))
        self.br("metric", fresh, "--name", "count", "--value", "1", "--unit", "count")
        self.br("close", fresh, "--status", "measured", "--report", str(new_report),
                "--summary", "new run")
        new_raw.unlink()
        result = self.gate(check=False)
        self.assertEqual(result.returncode, 1)
        self.assertIn(f"{fresh}: raw", result.stdout)
        new_raw.write_text('{"new": 1}\n')
        self.assertEqual(self.gate(check=False).returncode, 0)
        unmatched = self.root / "benchmarks/20261204-unmatched"
        unmatched.mkdir()
        (unmatched / "README.md").write_text("unmatched\n")
        result = self.gate(check=False)
        self.assertEqual(result.returncode, 1)
        self.assertIn("new benchmark entry has no new/edited", result.stdout)

    def test_regenerated_historical_entry_requires_unchanged_record(self):
        self.cmd("git", "sparse-checkout", "add", "benchmarks/20261204-old-run",
                 "benchmarks/20261204-unclaimed-run")
        old_pdf = self.root / "benchmarks/20261204-old-run/REPORT.pdf"
        old_pdf.write_bytes(b"%PDF-1.4\nregenerated\n")
        result = self.gate(check=False)
        self.assertEqual(result.returncode, 0, result.stdout)

        unclaimed_pdf = self.root / "benchmarks/20261204-unclaimed-run/REPORT.pdf"
        unclaimed_pdf.write_bytes(b"%PDF-1.4\nregenerated\n")
        result = self.gate(check=False)
        self.assertEqual(result.returncode, 1)
        self.assertIn("changed historical benchmark entry has no unchanged", result.stdout)

        self.cmd("git", "restore", "--", str(unclaimed_pdf.relative_to(self.root)))
        old_record = self.root / self.old_record
        record = json.loads(old_record.read_text())
        record["summary"] = "rewritten"
        old_record.write_text(json.dumps(record, indent=2, sort_keys=True) + "\n")
        result = self.gate(check=False)
        self.assertEqual(result.returncode, 1)
        self.assertIn("changed historical benchmark entry has no unchanged", result.stdout)
        self.assertIn("closed historical record is immutable", result.stdout)

    def test_changed_historical_evidence_and_record_reject(self):
        self.assertTrue(json.loads((self.root / self.old_record).read_text())["raw"][0]["uploaded"])
        self.cmd("git", "sparse-checkout", "add", "old")
        self.old_raw.write_text('{"tampered": true}\n')
        self.commit("change historical raw")
        self.cmd("git", "sparse-checkout", "set", "benchmarks/records", "benchmarks/progress")
        result = self.gate(check=False)
        self.assertEqual(result.returncode, 1)
        self.assertIn("changed raw", result.stdout)

        old_path = self.root / self.old_record
        record = json.loads(old_path.read_text())
        record["summary"] = "rewritten"
        old_path.write_text(json.dumps(record, indent=2, sort_keys=True) + "\n")
        self.br("report")
        result = self.gate(check=False)
        self.assertEqual(result.returncode, 1)
        self.assertIn("closed historical record is immutable", result.stdout)

    def test_changed_root_manifest_revalidates_historical_paths(self):
        (self.root / ".artifacts.json").write_text('{"files": {}}\n')
        result = self.gate(check=False)
        self.assertEqual(result.returncode, 1)
        self.assertIn("changed raw archive/s3-only.json", result.stdout)

    def test_skip_worktree_hidden_record_and_raw_edits_reject(self):
        record = self.root / self.old_record
        self.cmd("git", "update-index", "--skip-worktree", self.old_record)
        data = json.loads(record.read_text())
        data["summary"] = "hidden edit"
        record.write_text(json.dumps(data, indent=2, sort_keys=True) + "\n")
        result = self.gate(check=False)
        self.assertEqual(result.returncode, 1)
        self.assertIn("closed historical record is immutable", result.stdout)

        self.cmd("git", "update-index", "--no-skip-worktree", self.old_record)
        self.cmd("git", "restore", "--", self.old_record)
        self.cmd("git", "sparse-checkout", "add", "old")
        self.cmd("git", "update-index", "--skip-worktree", "old/raw.json")
        self.old_raw.write_text("hidden raw edit\n")
        result = self.gate(check=False)
        self.assertEqual(result.returncode, 1)
        self.assertIn("raw old/raw.json differs", result.stdout)

    def test_missing_base_record_metadata_and_malformed_new_entries_reject(self):
        self.cmd("git", "sparse-checkout", "set", "benchmarks/progress")
        result = self.gate(check=False)
        self.assertEqual(result.returncode, 1)
        self.assertIn("base record is absent from sparse checkout", result.stdout)

        self.cmd("git", "sparse-checkout", "add", "benchmarks/records")
        old = json.loads((self.root / self.old_record).read_text())
        new = self.root / "benchmarks/records/20261204T0100Z-malformed-new.json"
        old["id"] = new.stem
        old["entries"] = [7]
        new.write_text(json.dumps(old, indent=2, sort_keys=True) + "\n")
        self.br("report")
        result = self.gate(check=False)
        self.assertEqual(result.returncode, 1)
        self.assertIn("malformed new/edited record", result.stdout)
        self.assertNotIn("Traceback", result.stderr)


if __name__ == "__main__":
    unittest.main()
