#!/usr/bin/env python3
"""Deterministic positive and mutation-negative tests for the A10 verifier."""

from __future__ import annotations

import copy
import json
import sys
import unittest
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parent
FIXTURES = ROOT / "fixtures"
sys.path.insert(0, str(ROOT))

from verifier import verify  # noqa: E402


def set_path(root: Any, path: list[Any], value: Any) -> None:
    cursor = root
    for step in path[:-1]:
        cursor = cursor[step]
    cursor[path[-1]] = value


def delete_path(root: Any, path: list[Any]) -> None:
    cursor = root
    for step in path[:-1]:
        cursor = cursor[step]
    del cursor[path[-1]]


class A10VerifierTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.ir_bytes = (FIXTURES / "ir-positive.json").read_bytes()
        cls.source_bytes = (FIXTURES / "source.polys").read_bytes()
        cls.result_bytes = (FIXTURES / "result-minrank-sat.json").read_bytes()
        cls.result_obj = json.loads(cls.result_bytes)

    def test_positive_rank_one_and_group_replay(self) -> None:
        report = verify(self.ir_bytes, self.source_bytes, self.result_bytes)
        self.assertEqual(report["verdict"], "ADMITTED", report)
        self.assertEqual(report["status"], "SAT")
        self.assertIn("source_sha256", report["checks"])
        self.assertIn("polynomial_model", report["checks"])
        self.assertIn("quadratization_links", report["checks"])
        self.assertIn("minrank_rank_one", report["checks"])
        self.assertIn("group_relation", report["checks"])
        self.assertEqual(report["pcc"], "unverified")

    def test_unsat_without_proof_is_not_admitted(self) -> None:
        result = (FIXTURES / "result-unsat-no-proof.json").read_bytes()
        report = verify(self.ir_bytes, self.source_bytes, result)
        self.assertEqual(report["verdict"], "NOT_ADMITTED", report)
        self.assertEqual(report["error_code"], "UNSAT_NOT_ADMITTED")

    def test_declared_mutations_are_rejected(self) -> None:
        manifest = json.loads((FIXTURES / "mutations.json").read_text(encoding="utf-8"))
        self.assertEqual(manifest["schema"], "a10.verifier-mutations/v1")
        for case in manifest["cases"]:
            with self.subTest(case=case["id"]):
                source = self.source_bytes
                result_obj = copy.deepcopy(self.result_obj)
                for operation in case["operations"]:
                    if operation["target"] == "source":
                        self.assertEqual(operation["op"], "append_utf8")
                        source += operation["value"].encode("utf-8")
                    else:
                        self.assertEqual(operation["target"], "result")
                        if operation["op"] == "set":
                            set_path(result_obj, operation["path"], operation["value"])
                        elif operation["op"] == "delete":
                            delete_path(result_obj, operation["path"])
                        else:
                            self.fail(f"unknown mutation operation: {operation['op']}")
                result = json.dumps(result_obj, sort_keys=True).encode("utf-8")
                report = verify(self.ir_bytes, source, result)
                self.assertEqual(report["verdict"], case["expected_verdict"], report)
                self.assertEqual(report["error_code"], case["expected_error"], report)


if __name__ == "__main__":
    unittest.main()
