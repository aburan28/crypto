#!/usr/bin/env python3
"""Tests for tools/pcc/sign_proofs.py: signing a claim's unsigned proofs and
referencing the signatures, end to end through the CLI in a scratch repository.

    python3 tools/pcc/test_sign_proofs.py
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import pcc  # noqa: E402

SIGN = [sys.executable, str(HERE / "sign_proofs.py")]


def run(args: list[str], cwd: Path, env: dict[str, str] | None = None) -> subprocess.CompletedProcess:
    e = dict(os.environ, PCC_REPO=str(cwd))
    e.pop("PCC_KEYRING_REF", None)
    e.pop("PCC_KEYRING_SHA256", None)
    if env:
        e.update(env)
    return subprocess.run(SIGN + args, cwd=cwd, capture_output=True, text=True, env=e)


def pcc_run(args: list[str], cwd: Path) -> subprocess.CompletedProcess:
    e = dict(os.environ, PCC_REPO=str(cwd))
    e.pop("PCC_KEYRING_REF", None)
    e.pop("PCC_KEYRING_SHA256", None)
    return subprocess.run([sys.executable, str(HERE / "pcc.py")] + args,
                          cwd=cwd, capture_output=True, text=True, env=e)


class SignProofsTests(unittest.TestCase):
    def setUp(self):
        self.td = tempfile.TemporaryDirectory()
        self.repo = Path(self.td.name) / "repo"
        self.repo.mkdir()
        subprocess.run(["git", "init", "-q", "-b", "main", str(self.repo)], check=True)
        subprocess.run(["git", "-C", str(self.repo), "config", "user.email", "t@example.invalid"], check=True)
        subprocess.run(["git", "-C", str(self.repo), "config", "user.name", "t"], check=True)
        (self.repo / "pcc").mkdir()
        self.key = self.repo / "ci.key"
        r = pcc_run(["keygen", "--out", str(self.key), "--key-id", "ci-main"], self.repo)
        self.assertEqual(r.returncode, 0, r.stderr)
        pub = json.loads(r.stdout)
        (self.repo / pcc.KEYRING_PATH).write_text(json.dumps(
            {"schema": pcc.KEYRING_SCHEMA, "keys": [pub], "trusted_verifiers": []}))
        self.assertEqual(pcc_run(["ledger", "init"], self.repo).returncode, 0)
        # A valid replay certificate, raw data, and validator report: the two
        # minimum-proof groups a measurement claim needs.
        (self.repo / "replay-cert.json").write_text(json.dumps({
            "status": "verified", "scalars_verified": True, "runs": [{"seed": 0, "targets": 1}]}))
        (self.repo / "raw.txt").write_text("1.0\n")
        self.write_report()

    def tearDown(self):
        self.td.cleanup()

    def write_report(self):
        (self.repo / "validator-report.json").write_text(json.dumps({
            "status": "pass",
            "raw_data": [{"path": "raw.txt", "sha256": pcc.sha256_file(self.repo / "raw.txt")}],
            "headline": [{"name": "x", "claimed": 1.0, "recomputed": 1.0, "rel_tol": 1e-9}]}))

    def claim_path(self, cid: str) -> Path:
        return self.repo / pcc.CLAIMS_DIR / f"{cid}.json"

    def make_measurement(self) -> str:
        r = pcc_run(["claim", "new", "--kind", "measurement", "--statement",
                     "the fixture solves within its round cap", "--claim-type", "data",
                     "--proof", "replay:replay-cert.json",
                     "--proof", "recompute:validator-report.json"], self.repo)
        self.assertEqual(r.returncode, 0, r.stderr)
        return Path(r.stdout.strip()).stem

    def make_statement_with_attestation(self) -> str:
        r = pcc_run(["claim", "new", "--kind", "statement", "--statement", "scoped observation",
                     "--claim-type", "data", "--proof", "attestation:raw.txt"], self.repo)
        self.assertEqual(r.returncode, 0, r.stderr)
        return Path(r.stdout.strip()).stem

    def sign(self, cid: str, *extra: str) -> subprocess.CompletedProcess:
        return run(["--sign-key", str(self.key), "--key-id", "ci-main", *extra, cid], self.repo)

    def test_signing_flips_measurement_to_pass_and_verified(self):
        cid = self.make_measurement()
        before = pcc.claim_digest(json.loads(self.claim_path(cid).read_text()))
        v = pcc_run(["verify", cid, "--json"], self.repo)
        self.assertEqual(v.returncode, 2, v.stdout + v.stderr)
        self.assertEqual(json.loads(v.stdout)["verdict"], "not_covered")
        r = self.sign(cid, "--json")
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        report = json.loads(r.stdout)
        self.assertTrue(report["changed"])
        self.assertEqual(len(report["signed"]), 2)
        kinds = {s["subject_kind"] for s in report["signed"]}
        self.assertEqual(kinds, {"replay-certificate", "validator-report"})
        self.assertEqual(pcc.claim_digest(json.loads(self.claim_path(cid).read_text())), report["claim_sha256_after"])
        self.assertNotEqual(report["claim_sha256_after"], before)
        self.assertTrue((self.repo / "replay-cert.sig.json").is_file())
        self.assertTrue((self.repo / "validator-report.sig.json").is_file())
        v = pcc_run(["verify", cid, "--json"], self.repo)
        self.assertEqual(v.returncode, 0, v.stdout + v.stderr)
        self.assertEqual(json.loads(v.stdout)["verdict"], "pass")
        self.assertEqual(pcc_run(["verdict", cid, "--sign-key", str(self.key),
                                  "--key-id", "ci-main"], self.repo).returncode, 0)
        s = pcc_run(["standing", cid, "--json"], self.repo)
        self.assertEqual(s.returncode, 0)
        self.assertEqual(json.loads(s.stdout)["standing"], "verified")

    def test_dry_run_writes_nothing(self):
        cid = self.make_measurement()
        digest_before = pcc.claim_digest(json.loads(self.claim_path(cid).read_text()))
        r = self.sign(cid, "--json", "--dry-run")
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        report = json.loads(r.stdout)
        self.assertTrue(report["would_change"])
        self.assertFalse(report["changed"])
        self.assertFalse((self.repo / "replay-cert.sig.json").exists())
        self.assertFalse((self.repo / "validator-report.sig.json").exists())
        self.assertEqual(pcc.claim_digest(json.loads(self.claim_path(cid).read_text())), digest_before)

    def test_flip_only_leaves_other_kinds_untouched(self):
        cid = self.make_statement_with_attestation()
        digest_before = pcc.claim_digest(json.loads(self.claim_path(cid).read_text()))
        r = self.sign(cid, "--json", "--flip-only")
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        report = json.loads(r.stdout)
        self.assertIn("policy", report)
        self.assertFalse(report["would_change"])
        self.assertFalse((self.repo / "raw.sig.json").exists())
        self.assertEqual(pcc.claim_digest(json.loads(self.claim_path(cid).read_text())), digest_before)

    def test_flip_only_signs_a_complete_measurement(self):
        cid = self.make_measurement()
        r = self.sign(cid, "--json", "--flip-only")
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        report = json.loads(r.stdout)
        self.assertTrue(report["changed"])
        self.assertEqual(len(report["signed"]), 2)

    def test_pin_mismatch_is_skipped_not_forced(self):
        cid = self.make_measurement()
        (self.repo / "replay-cert.json").write_text(json.dumps(
            {"status": "verified", "scalars_verified": True, "runs": [{"seed": 1}]}))
        digest_before = pcc.claim_digest(json.loads(self.claim_path(cid).read_text()))
        r = self.sign(cid, "--json")
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        report = json.loads(r.stdout)
        self.assertEqual(len(report["signed"]), 1)  # only the recompute report signed
        skipped = [s for s in report["skipped"] if s["proof"] == "replay"]
        self.assertEqual(len(skipped), 1)
        self.assertIn("does not hash to its pin", skipped[0]["reason"])
        self.assertFalse((self.repo / "replay-cert.sig.json").exists())
        self.assertEqual(pcc.claim_digest(json.loads(self.claim_path(cid).read_text())), report["claim_sha256_after"])
        self.assertNotEqual(report["claim_sha256_after"], digest_before)

    def test_second_run_is_a_no_op(self):
        cid = self.make_measurement()
        first = self.sign(cid, "--json")
        self.assertEqual(first.returncode, 0, first.stdout + first.stderr)
        digest = pcc.claim_digest(json.loads(self.claim_path(cid).read_text()))
        sig = (self.repo / "replay-cert.sig.json").read_bytes()
        second = self.sign(cid, "--json")
        self.assertEqual(second.returncode, 0, second.stdout + second.stderr)
        report = json.loads(second.stdout)
        self.assertFalse(report["changed"])
        self.assertEqual(len(report["signed"]), 0)
        self.assertEqual(sum(1 for s in report["skipped"] if "already references" in s["reason"]), 2)
        self.assertEqual(pcc.claim_digest(json.loads(self.claim_path(cid).read_text())), digest)
        self.assertEqual((self.repo / "replay-cert.sig.json").read_bytes(), sig)

    def test_invalid_claim_is_refused(self):
        cid = self.make_measurement()
        path = self.claim_path(cid)
        claim = json.loads(path.read_text())
        claim.pop("statement")
        path.write_text(json.dumps(claim, indent=1, sort_keys=True) + "\n")
        r = self.sign(cid)
        self.assertEqual(r.returncode, 3)
        self.assertIn("not valid", r.stderr)

    def test_attestation_is_signed_under_the_artifact_subject_kind(self):
        cid = self.make_statement_with_attestation()
        r = self.sign(cid, "--json")
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        report = json.loads(r.stdout)
        self.assertEqual(len(report["signed"]), 1)
        self.assertEqual(report["signed"][0]["subject_kind"], "artifact")
        sig = json.loads((self.repo / "raw.sig.json").read_text())
        self.assertEqual(sig["subject_kind"], "artifact")
        self.assertEqual(sig["key_id"], "ci-main")
        # The proof itself verifies once signed (the claim's kind still lacks
        # its minimum-proof groups, which is a separate, honest outcome).
        v = pcc_run(["verify", cid, "--json"], self.repo)
        proofs = json.loads(v.stdout)["proofs"]
        self.assertEqual(proofs[0]["verdict"], "pass")

    def test_missing_artifact_is_skipped(self):
        cid = self.make_measurement()
        (self.repo / "validator-report.json").unlink()
        r = self.sign(cid, "--json")
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        report = json.loads(r.stdout)
        self.assertEqual(len(report["signed"]), 1)
        self.assertTrue(any(s["proof"] == "recompute" and "does not exist" in s["reason"]
                            for s in report["skipped"]))


if __name__ == "__main__":
    unittest.main(verbosity=2)
