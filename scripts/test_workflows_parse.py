#!/usr/bin/env python3
"""Every workflow file must parse as YAML.

A workflow GitHub cannot parse does not fail loudly in the way a failing step
does: it produces a run with no jobs, named after the file path rather than the
workflow, and the checks inside it simply stop happening. That is how
`.github/workflows/polynomial-reuse.yml` spent four days red on every push to
main while its redis-cache correctness tests -- the whole point of the file --
ran not once. The cause was one character:

    - run: cargo test --release --features redis-cache --lib koblitz_groebner::

A plain YAML scalar may not end in a colon, so the trailing `::` of a module
filter turns the line into a mapping and the file into a parse error. It is
invisible in review, it does not resemble a broken pipeline, and nothing else
in 85 workflow files would report it.

This test is deliberately narrower than a workflow linter. It asserts only
that each file parses and has the two keys a workflow cannot work without,
because that is the failure mode that hides.
"""

import os
import pathlib
import re
import shutil
import subprocess
import tempfile
import unittest

try:
    import yaml
except ImportError:  # pragma: no cover - exercised only where PyYAML is absent
    yaml = None

WORKFLOWS = pathlib.Path(__file__).resolve().parent.parent / ".github" / "workflows"


@unittest.skipIf(yaml is None, "PyYAML not installed")
class WorkflowsParse(unittest.TestCase):
    def files(self):
        found = sorted(WORKFLOWS.glob("*.yml")) + sorted(WORKFLOWS.glob("*.yaml"))
        self.assertTrue(found, "no workflow files found at %s" % WORKFLOWS)
        return found

    def test_every_workflow_parses_as_yaml(self):
        broken = []
        for path in self.files():
            try:
                yaml.safe_load(path.read_text(encoding="utf-8"))
            except yaml.YAMLError as err:
                mark = getattr(err, "problem_mark", None)
                broken.append("%s: %s%s" % (
                    path.name,
                    getattr(err, "problem", err),
                    " (line %d)" % (mark.line + 1) if mark else ""))
        self.assertEqual(broken, [], "unparseable workflow files: " + "; ".join(broken))

    def test_every_workflow_declares_a_trigger_and_a_job(self):
        for path in self.files():
            doc = yaml.safe_load(path.read_text(encoding="utf-8"))
            with self.subTest(workflow=path.name):
                self.assertIsInstance(doc, dict, "workflow is not a mapping")
                # PyYAML resolves the bare key `on` to the boolean True.
                self.assertTrue(doc.get("on") or doc.get(True), "no `on:` triggers")
                self.assertTrue(doc.get("jobs"), "no `jobs:`")

    def test_a_trailing_colon_in_a_run_step_is_caught(self):
        """The check discriminates: this is the exact text that broke main."""
        with self.assertRaises(yaml.YAMLError):
            yaml.safe_load(
                "jobs:\n  j:\n    steps:\n"
                "      - run: cargo test --lib koblitz_groebner::\n")
        yaml.safe_load(
            "jobs:\n  j:\n    steps:\n"
            '      - run: "cargo test --lib koblitz_groebner::"\n')

    def test_historical_koblitz_stages_are_manual_only(self):
        # Shared path filters (for example examples/koblitz_rank_fixture.rs)
        # used to enqueue dozens of stage workflows on one PR and starve
        # GitHub-hosted runners across the account. Keep them dispatch-only.
        offenders = []
        for path in sorted(WORKFLOWS.glob("koblitz-stage*.yml")):
            doc = yaml.safe_load(path.read_text(encoding="utf-8"))
            on = doc.get("on") or doc.get(True)
            if on == "workflow_dispatch":
                continue
            if isinstance(on, dict) and set(on.keys()) == {"workflow_dispatch"}:
                continue
            offenders.append(path.name)
        self.assertEqual(
            offenders,
            [],
            "koblitz-stage workflows must be workflow_dispatch-only; "
            "PR triggers flood the hosted-runner pool: " + ", ".join(offenders),
        )


@unittest.skipIf(yaml is None, "PyYAML not installed")
class WorkflowsRunBlockSyntax(unittest.TestCase):
    """Every `run:` block must parse as bash.

    A workflow that YAML-parses can still carry a shell script bash cannot
    parse -- `if ...; do` where `; then` belongs. The step then dies with a
    syntax error the instant it starts, and the check inside it never runs:
    that is how the pcc sign job computed no verdicts at all on 2026-12-14
    while its gate stayed green. GitHub expressions are replaced with a
    placeholder before the check; steps with a non-bash shell are skipped.
    """

    def test_every_run_block_parses_as_bash(self):
        if shutil.which("bash") is None:
            self.skipTest("bash not installed")
        expr = re.compile(r"\$\{\{[^}]*\}\}")
        checked = 0
        bad = []
        found = sorted(WORKFLOWS.glob("*.yml")) + sorted(WORKFLOWS.glob("*.yaml"))
        self.assertTrue(found, "no workflow files found at %s" % WORKFLOWS)
        for path in found:
            try:
                doc = yaml.safe_load(path.read_text(encoding="utf-8"))
            except (yaml.YAMLError, OSError, UnicodeDecodeError):
                continue  # the YAML test reports unparseable files
            if not isinstance(doc, dict):
                continue
            for job_id, job in (doc.get("jobs") or {}).items():
                if not isinstance(job, dict):
                    continue
                for step_index, step in enumerate(job.get("steps") or []):
                    if not isinstance(step, dict):
                        continue
                    shell = str(step.get("shell", "")).lower()
                    if shell and shell not in ("bash", "sh"):
                        continue  # pwsh/python/cmd run blocks are not bash
                    command = step.get("run")
                    if not isinstance(command, str):
                        continue
                    checked += 1
                    clean = expr.sub("GH_EXPR", command)
                    with tempfile.NamedTemporaryFile("w", suffix=".sh", delete=False) as fh:
                        fh.write(clean)
                        tmp = fh.name
                    try:
                        proc = subprocess.run(["bash", "-n", tmp],
                                              capture_output=True, text=True)
                    finally:
                        os.unlink(tmp)
                    if proc.returncode != 0:
                        err = proc.stderr.strip().splitlines()
                        bad.append("%s: jobs.%s.steps[%d]: %s" % (
                            path.name, job_id, step_index,
                            err[-1] if err else "bash -n failed"))
        self.assertGreater(checked, 1000, "suspiciously few run blocks found")
        self.assertEqual(bad, [], "run blocks that do not parse as bash:\n" + "\n".join(bad))


if __name__ == "__main__":
    unittest.main()
