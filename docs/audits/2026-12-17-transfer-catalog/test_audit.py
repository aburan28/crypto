"""Local checks for the Git catalog diagnostic. No repository objects are needed."""
import contextlib
import io
import json
import subprocess
import sys
import unittest
from unittest.mock import patch

import audit


class AuditTests(unittest.TestCase):
    def setUp(self):
        self.paths = ["a", "β"]
        self.source = {"a": b"\x00\x01\x02", "β": b"value"}
        self.saved = {k: audit.identity(v) for k, v in self.source.items()}
        self.rows = [dict(path=k, **v) for k, v in self.saved.items()]
        self.metadata = {"source_files": self.rows, "source_paths": self.paths,
                         "source_digest_encoding": audit.ENCODING["odd"]}
        self.pin = (2, audit.sha("a\nβ".encode()))
        audit.measure.cache_clear()
        self.addCleanup(audit.measure.cache_clear)

    def parse(self):
        with patch.dict(audit.PATH_PINS, {"odd": self.pin}):
            return audit.manifest(self.metadata, "odd")

    def test_ordered_utf8_digest_matches_existing_node_vector(self):
        self.assertEqual(self.saved, self.parse())
        with patch.object(audit, "blob", side_effect=lambda _, p: self.source[p]):
            digest, files = audit.measure("fixture", tuple(self.paths))
            reversed_digest, _ = audit.measure("fixture", tuple(reversed(self.paths)))
        self.assertEqual(digest, "96250a886e5b00e8577d74f4c34217c8036b15aa03203a2ee447db06663a6583")
        self.assertEqual(files, self.saved)
        self.assertNotEqual(digest, reversed_digest)

    def test_aggregate_match_does_not_hide_stale_file_records(self):
        saved = {"a": audit.identity(b"different"), "β": dict(self.saved["β"], bytes=42)}
        result = audit.compare(saved, "a" * 64, "a" * 64, self.saved)
        self.assertTrue(result["combined_matches"])
        self.assertEqual(set(result["file_mismatches"]), set(self.paths))
        self.assertFalse(result["matches"])

    def test_matching_file_records_do_not_hide_a_stale_digest(self):
        result = audit.compare(self.saved, "a" * 64, "b" * 64, self.saved)
        self.assertEqual(result["file_mismatches"], {})
        self.assertFalse(result["matches"])

    def test_reordered_omitted_and_duplicate_paths(self):
        for rows in (self.rows[::-1], self.rows[:1], [self.rows[0]] * 2):
            with self.subTest(rows=rows), self.assertRaises(ValueError):
                self.metadata.update(source_files=rows, source_paths=[r["path"] for r in rows])
                self.parse()

    def test_declared_order_and_framing(self):
        for key, bad in (("source_paths", self.paths[::-1]), ("source_digest_encoding", "other")):
            with patch.dict(self.metadata, {key: bad}), self.assertRaises(ValueError):
                self.parse()

    def test_bad_record_types_and_digest(self):
        for key, bad in (("bytes", True), ("bytes", -1), ("bytes", 3.0), ("sha256", "x" * 64)):
            with patch.dict(self.rows[0], {key: bad}), self.assertRaises(ValueError):
                self.parse()

    def test_path_objects_cannot_substitute_for_lists(self):
        for name in ("source_paths", "source_files"):
            with patch.dict(self.metadata, {name: self.saved}), self.assertRaises(ValueError):
                self.parse()

    def test_false_or_missing_receipt_claims(self):
        checks = dict.fromkeys(audit.BINARY_CHECKS, True)
        receipt = {"status": "producer_source_digest_bound_to_recorded_git_tree",
                   "source_files_checked": 2, "source_files": self.rows, "checks": checks}
        self.assertTrue(audit.valid_receipt_claims(receipt))
        for field, value in (("status", "fail"), ("checks", {}),
                             ("checks", dict(checks, all_source_blobs_utf8=1)),
                             ("source_files_checked", 2.0), ("source_files_checked", 3)):
            with patch.dict(receipt, {field: value}):
                self.assertFalse(audit.valid_receipt_claims(receipt))

    def test_empty_revision_cannot_fall_back_to_history(self):
        with patch.object(sys, "argv", ["audit.py", "--revision", ""]), \
             patch.object(audit, "history") as history, contextlib.redirect_stderr(io.StringIO()):
            self.assertEqual(audit.main(), 2)
            history.assert_not_called()

    def test_duplicate_json_keys(self):
        with self.assertRaises(ValueError):
            json.loads('{"files": [], "files": []}', object_pairs_hook=audit.unique_keys)

    def test_workflow_requires_one_pin_of_each_kind(self):
        sha = 'odd_corpus_sha256="' + "b" * 64 + '"\n'
        size = 'odd_corpus_bytes="712"\n'
        self.assertEqual(audit.workflow_pin(sha + size), {"sha256": "b" * 64, "bytes": 712})
        for text in (sha, size, sha + size + sha, sha + size + size, sha + size.replace("712", "03")):
            with self.subTest(text=text), self.assertRaises(ValueError):
                audit.workflow_pin(text)

    def test_wrong_pin_or_receipt_fails_even_when_sources_agree(self):
        good = {"at_producer": {"matches": True}, "at_snapshot": {"matches": True}}
        row = {"odd": dict(good, workflow_matches=True, proof_bytes_match=True),
               "binary": dict(good, receipt_matches=True)}
        self.assertTrue(audit.matches(row))
        for name, field in (("odd", "workflow_matches"), ("odd", "proof_bytes_match"),
                            ("binary", "receipt_matches")):
            with patch.dict(row[name], {field: False}):
                self.assertFalse(audit.matches(row))

    def test_bad_commit_fails_before_git(self):
        for rev in ("HEAD", "ab" * 19, "A" * 40, "0" * 40 + ":path"):
            with patch.object(audit.subprocess, "check_output") as call, self.assertRaises(ValueError):
                audit.blob(rev, "a")
            call.assert_not_called()

    def test_missing_object_is_an_input_error(self):
        with patch.object(sys, "argv", ["audit.py", "--revision", "a" * 40]), \
             patch.object(audit, "blob", side_effect=subprocess.CalledProcessError(128, "git")), \
             contextlib.redirect_stderr(io.StringIO()):
            self.assertEqual(audit.main(), 2)


if __name__ == "__main__":
    unittest.main()
