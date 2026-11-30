"""Presentation checks: retain measured units and preserve unrelated results."""
import copy
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import build_ic_leaderboard as builder


class BasefieldPanel(unittest.TestCase):
    def setUp(self):
        self.raw = builder.load(builder.SOURCES["p192_basefield_component"])

    def test_copies_native_observations_without_recomputing_ratios(self):
        component = builder.p192_basefield_component()
        cpu = component["rows"][0]
        self.assertEqual(cpu["unit"], "ns/call")
        self.assertEqual(cpu["median"], self.raw["summary"]["thread_cpu_ns_per_call"]["trace_a"]["median"])
        paired = next(row for row in self.raw["paired_comparisons"]
                      if row["baseline"] == "trace_a" and row["clock"] == "thread_cpu_ns_per_call")
        self.assertEqual(component["rows"][2]["median"], paired["summary"]["median"])
        self.assertEqual(component["setup"], self.raw["setup"])
        self.assertIn("no L2 admission", builder.p192_basefield_html(component))
        self.assertEqual(component["replay"]["stored_fixtures"], 28)
        self.assertEqual(component["replay"]["additional_fixtures"], 12)
        self.assertEqual(len(component["external_correctness"]["checks"]), 16)
        self.assertEqual(component["external_matrix"]["audit"]["aa_failed"], 11)
        self.assertEqual(component["resultant_matrix"]["audit"]["aa_failed"], 18)
        self.assertIn("30/48 A/A", builder.p192_basefield_html(component))
        self.assertIn("FAIL", builder.p192_basefield_html(component))

    def test_matrix_audit_cannot_bind_a_different_run(self):
        original_load = builder.load
        for key in ("p192_external_audit", "p192_resultant_audit"):
            with self.subTest(key=key):
                audit = original_load(builder.SOURCES[key])
                audit["result_sha256"] = "0" * 64
                with patch.object(builder, "load", side_effect=lambda path: (
                        audit if path == builder.SOURCES[key] else original_load(path))):
                    with self.assertRaisesRegex(ValueError, "bind the exact complete native run"):
                        builder.p192_basefield_component()

    def test_external_comparison_cannot_bind_changed_inputs(self):
        original_load = builder.load
        for name in ("polynomial", "gmp_replay", "reference"):
            with self.subTest(name=name):
                external = original_load(builder.SOURCES["p192_basefield_pari"])
                external["input_sha256"][name] = "0" * 64
                with patch.object(builder, "load", side_effect=lambda path: (
                        external if path == builder.SOURCES["p192_basefield_pari"] else original_load(path))):
                    with self.assertRaisesRegex(ValueError, "bind both exact input runs"):
                        builder.p192_basefield_component()

    def test_replay_cannot_be_attached_to_a_different_run(self):
        replay = builder.load(builder.SOURCES["p192_basefield_replay"])
        replay["input_sha256"]["polynomial"] = "0" * 64
        with patch.object(builder, "load", side_effect=lambda path: (
                self.raw if path == builder.SOURCES["p192_basefield_component"] else replay)):
            with self.assertRaisesRegex(ValueError, "bind this exact polynomial run"):
                builder.p192_basefield_component()

    def test_failed_or_incomplete_evidence_is_rejected(self):
        for mutation in ("aa", "identity", "fixtures", "rounds"):
            with self.subTest(mutation=mutation):
                raw = copy.deepcopy(self.raw)
                if mutation == "aa":
                    raw["aa_controls"][0]["accepted"] = False
                elif mutation == "identity":
                    raw["rational_certificate"]["identity_zero"] = False
                elif mutation == "fixtures":
                    raw["qualification"]["fixtures"].pop()
                else:
                    raw["summary"]["thread_cpu_ns_per_call"]["trace_a"]["n"] = 8
                with patch.object(builder, "load", return_value=raw):
                    with self.assertRaises(ValueError):
                        builder.p192_basefield_component()

    def test_narrow_refresh_preserves_other_data_and_is_idempotent(self):
        component = builder.p192_basefield_component()
        original = {"sources": {"old": {"path": "old.json", "sha256": "unchanged"}},
                    "ranked": [{"value": 1.234567890123456}], "old_component": {"validated": False}}
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            (root / "docs/ic").mkdir(parents=True)
            out_json = root / "docs/ic/leaderboard.json"
            out_md = root / "docs/ic/LEADERBOARD.md"
            out_html = root / "docs/ic-leaderboard.html"
            scoreboard = root / "docs/index-calculus-scoreboard.html"
            out_json.write_text(json.dumps(original))
            out_md.write_text("Prior content stays.\n")
            out_html.write_text("<body>Prior HTML stays.</body>\n")
            scoreboard.write_text("<body>Prior scoreboard stays.</body>\n")
            with (patch.object(builder, "REPO", root),
                  patch.object(builder, "OUT_JSON", out_json),
                  patch.object(builder, "OUT_MD", out_md),
                  patch.object(builder, "OUT_HTML", out_html),
                  patch.object(builder, "p192_basefield_component", return_value=component),
                  patch.object(builder, "sha256", return_value="new-source-pin")):
                builder.refresh_p192_basefield()
                first = {p: p.read_bytes() for p in (out_json, out_md, out_html, scoreboard)}
                builder.refresh_p192_basefield()
                self.assertEqual(first, {p: p.read_bytes() for p in first})
            updated = json.loads(out_json.read_text())
            updated.pop("p192_basefield_component")
            updated["sources"].pop("p192_basefield_component")
            updated["sources"].pop("p192_basefield_replay")
            updated["sources"].pop("p192_basefield_pari")
            updated["sources"].pop("p192_external_matrix")
            updated["sources"].pop("p192_external_audit")
            updated["sources"].pop("p192_resultant_matrix")
            updated["sources"].pop("p192_resultant_audit")
            self.assertEqual(updated, original)
            self.assertTrue(out_md.read_text().startswith("Prior content stays.\n"))
            self.assertTrue(out_html.read_text().startswith("<body>Prior HTML stays."))


if __name__ == "__main__":
    unittest.main()
