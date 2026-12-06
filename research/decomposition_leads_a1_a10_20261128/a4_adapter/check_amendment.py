#!/usr/bin/env python3
"""Stdlib checker and mutation controls for the prospective A4 amendment."""

from __future__ import annotations

import argparse
import copy
import hashlib
import json
from pathlib import Path


HERE = Path(__file__).resolve().parent
AMENDMENT = HERE / "amendment.json"
SCHEMA = HERE / "amendment.schema.json"
SPEC = HERE / "spec.json"
RUNNER = HERE / "run_ladder.py"


class InvalidAmendment(ValueError):
    """The prospective amendment does not bind the frozen experiment."""


def read_json(path: Path):
    with path.open(encoding="utf-8") as handle:
        return json.load(handle)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def require(condition: bool, message: str):
    if not condition:
        raise InvalidAmendment(message)


def validate(amendment: dict, source_root: Path, workspace_root: Path) -> dict:
    schema = read_json(SCHEMA)
    spec = read_json(SPEC)
    required = set(schema["required"])
    require(set(amendment) == required, "top-level fields differ from schema")
    require(amendment["schema"] == "lead-testing.external-builder-amendment/v1",
            "wrong amendment schema")
    require(amendment["amendment_id"] ==
            "A4-radical-divisor-external-builder-20261129", "wrong amendment id")
    require(amendment["state"] == "prospective-ready-for-review",
            "this checker admits only the prospective review state")
    require(amendment["approved"] is False,
            "prospective amendment must not claim approval")

    bindings = amendment["bindings"]
    require(bindings["spec_sha256"] == sha256(SPEC), "spec binding mismatch")
    require(bindings["run_ladder_sha256"] == sha256(RUNNER), "runner binding mismatch")
    require(bindings["checker_sha256"] == sha256(Path(__file__).resolve()),
            "checker self-binding mismatch")
    require(bindings["schema_sha256"] == sha256(SCHEMA), "schema binding mismatch")
    require(bindings["builder_revision"] == spec["source_revision"],
            "builder revision differs from spec")
    require(bindings["builder_subtree"] == spec["source_subtree"],
            "builder subtree differs from spec")
    require(bindings["source_files"] == spec["source_files"],
            "source-file map differs from spec")

    source_observed = {}
    for relative, expected in spec["source_files"].items():
        path = source_root / relative
        require(path.is_file(), f"missing source {relative}")
        observed = sha256(path)
        require(observed == expected, f"source hash mismatch: {relative}")
        source_observed[relative] = observed

    lead_runner = workspace_root / "tools" / "lead_sweep.py"
    registry = workspace_root / "docs" / "lead-testing" / "registry.json"
    require(lead_runner.is_file(), "lead-sweep runner missing")
    require(registry.is_file(), "lead-sweep registry missing")
    require(bindings["lead_sweep_revision"] == spec["lead_sweep_revision"],
            "lead-sweep revision differs from spec")
    require(bindings["lead_sweep_runner_sha256"] == sha256(lead_runner),
            "lead-sweep runner binding mismatch")
    registry_hash = sha256(registry)
    require(bindings["lead_sweep_registry_sha256"] == registry_hash,
            "lead-sweep registry binding mismatch")
    require(registry_hash == spec["lead_sweep_registry_sha256"],
            "registry differs from experiment spec")

    resources = amendment["resources"]
    expected_resources = dict(spec["resources"])
    expected_resources["watchdog_implementation"] = "tools/lead_sweep.py:watched_run"
    expected_resources["watchdog_poll_seconds"] = 0.25
    expected_resources["cell_order"] = "parse-control-then-listed-cells"
    require(resources == expected_resources, "resource semantics changed")
    require(resources["process_tree_rss_ceiling_gib"] == 58, "RSS ceiling changed")
    require(resources["host_available_floor_gib"] == 2, "host floor changed")
    require(resources["cell_wall_seconds"] == 36000, "cell wall changed")
    require(resources["automatic_retries"] == 0, "retry rule changed")
    require(resources["concurrency"] == 1, "concurrency changed")

    require(amendment["fixed_inputs"] == spec["fixed_inputs"],
            "fixed inputs changed")
    require(amendment["parse_control"] == spec["parse_control"],
            "parse control changed")
    require(amendment["cells"] == spec["cells"], "cell list/order changed")
    require(amendment["decision_rule"] == spec["decision_rule"],
            "decision rule changed")

    scope = amendment["scope"]
    require(scope == {
        "lead": "A4",
        "exception": "frozen-external-builder-only",
        "does_not_relax": "lead-testing plug-in rule for any other lead",
        "measurement_state": "no high-memory cells started"
    }, "scope broadened or status changed")

    custody = amendment["custody"]
    require(custody["visibility"] == "private-encrypted-receipt-root",
            "receipt visibility changed")
    required_artifacts = {
        "manifest.json", "summary.json", "solver.log", "watchdog.json",
        "result.json", "input.ms", "input_sha256", "tool_binary_sha256",
        "source_sha256", "job_uid", "pod_uid", "image_digest"
    }
    require(set(custody["required_artifacts"]) == required_artifacts,
            "custody artifact set changed")
    require(custody["duplicate_policy"] == "refuse-existing-output-and-check-live-jobs",
            "duplicate policy changed")
    require(custody["recovery"] == "no-retry-fresh-nonresumable-cells",
            "recovery policy changed")

    required_invalidations = {
        "amendment-not-approved", "binding-hash-mismatch", "source-hash-mismatch",
        "registry-hash-mismatch", "unverified-image-digest", "tool-version-mismatch",
        "effective-memory-below-64-gib", "resource-envelope-change",
        "cell-list-or-order-change", "parse-control-failure", "ambiguous-solver-record",
        "missing-input-custody", "duplicate-job-or-output", "deadline-expired",
        "cost-balance-unknown-or-exhausted", "automatic-retry", "wrong-logarithm-or-witness"
    }
    require(set(amendment["invalidation"]) == required_invalidations,
            "invalidation set changed")

    oci = amendment["oci_plan"]
    require(oci["path"] == "oci/image-plan.json", "OCI plan path changed")
    require(oci["state"] == "blocked-missing-real-digests",
            "OCI plan must remain blocked until real digests are supplied")
    require(oci["launch_allowed"] is False, "OCI plan cannot authorize launch")
    image_plan_path = HERE / oci["path"]
    dockerfile_path = HERE / "oci" / "Dockerfile.a4.in"
    require(image_plan_path.is_file(), "OCI image plan missing")
    require(dockerfile_path.is_file(), "OCI Dockerfile template missing")
    require(oci["image_plan_sha256"] == sha256(image_plan_path),
            "OCI image plan binding mismatch")
    require(oci["dockerfile_template_sha256"] == sha256(dockerfile_path),
            "OCI Dockerfile binding mismatch")
    image_plan = read_json(image_plan_path)
    require(image_plan["state"] == "blocked-missing-real-digests",
            "OCI image plan state changed")
    require(image_plan["launch_allowed"] is False,
            "OCI image plan cannot authorize launch")
    require(image_plan["base_image"]["digest"] is None,
            "unreviewed base digest must not be filled silently")
    require(image_plan["output_image"]["digest"] is None,
            "unreviewed output digest must not be filled silently")

    return {
        "amendment_sha256": sha256(AMENDMENT),
        "schema_sha256": sha256(SCHEMA),
        "checker_sha256": sha256(Path(__file__).resolve()),
        "spec_sha256": sha256(SPEC),
        "run_ladder_sha256": sha256(RUNNER),
        "lead_sweep_runner_sha256": sha256(lead_runner),
        "lead_sweep_registry_sha256": registry_hash,
        "oci_image_plan_sha256": sha256(image_plan_path),
        "oci_dockerfile_template_sha256": sha256(dockerfile_path),
        "source_files": source_observed,
        "state": amendment["state"],
        "approved": amendment["approved"]
    }


def mutation_controls(amendment: dict, source_root: Path, workspace_root: Path):
    controls = []

    def rejected(name, mutate):
        candidate = copy.deepcopy(amendment)
        mutate(candidate)
        try:
            validate(candidate, source_root, workspace_root)
        except InvalidAmendment as exc:
            controls.append({"name": name, "expected": "reject", "observed": "reject",
                             "reason": str(exc)})
            return
        raise AssertionError(f"mutation was accepted: {name}")

    rejected("mutate-spec-hash",
             lambda x: x["bindings"].__setitem__("spec_sha256", "0" * 64))
    rejected("mutate-source-hash",
             lambda x: x["bindings"]["source_files"].__setitem__(
                 "symblock/symint.py", "0" * 64))
    rejected("mutate-rss-ceiling",
             lambda x: x["resources"].__setitem__("process_tree_rss_ceiling_gib", 59))
    rejected("mutate-host-floor",
             lambda x: x["resources"].__setitem__("host_available_floor_gib", 0.5))
    rejected("mutate-cell-order", lambda x: x["cells"].reverse())
    rejected("mutate-parse-degree",
             lambda x: x["parse_control"].__setitem__("expected_solving_degree", 7))
    rejected("mutate-decision-rule",
             lambda x: x.__setitem__("decision_rule", "changed"))
    rejected("mutate-retries",
             lambda x: x["resources"].__setitem__("automatic_retries", 1))
    rejected("claim-premature-approval", lambda x: x.__setitem__("approved", True))
    return controls


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--source-root", required=True)
    parser.add_argument("--workspace-root", required=True)
    parser.add_argument("--out")
    parser.add_argument("--self-test", action="store_true")
    args = parser.parse_args()
    amendment = read_json(AMENDMENT)
    source_root = Path(args.source_root).resolve()
    workspace_root = Path(args.workspace_root).resolve()
    observed = validate(amendment, source_root, workspace_root)
    controls = mutation_controls(amendment, source_root, workspace_root) \
        if args.self_test else []
    receipt = {
        "schema": "lead-testing.external-builder-amendment-check/v1",
        "positive": "pass",
        "observed": observed,
        "mutation_controls": controls,
        "mutation_controls_passed": len(controls),
        "review_state": "ready-for-review-not-approved"
    }
    rendered = json.dumps(receipt, indent=2, sort_keys=True) + "\n"
    if args.out:
        Path(args.out).write_text(rendered, encoding="utf-8")
    print(rendered, end="")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
