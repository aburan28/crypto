#!/usr/bin/env python3
"""Independently replay the frozen Kummer tensor held-out witnesses.

This verifier deliberately does not import the Rust candidate or its Python
helpers.  It reimplements affine arithmetic with Python integers, validates
all public inputs, and replays both candidate and generic-control witnesses.
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
from typing import Any


BASE_SIZES = (12, 16, 31)
KINDS = ("natural", "planted")
EXPECTED_CURVE = {
    "p": 2_147_483_647,
    "a": 847_514_846,
    "b": 2_087_444_724,
    "order": 2_147_446_831,
}
EXPECTED_TOPOLOGY = "(((0,1),(2,7)),((3,4),(5,6)))"
EXPECTED_DD_ORDERS = ([0, 1, 2, 7], [3, 4, 5, 6])

Point = tuple[int, int] | None


def load(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def as_point(value: dict[str, Any]) -> tuple[int, int]:
    return int(value["x"]), int(value["y"])


def on_curve(point: Point, curve: dict[str, int]) -> bool:
    if point is None:
        return True
    x, y = point
    p = curve["p"]
    return 0 <= x < p and 0 <= y < p and (y * y - x * x * x - curve["a"] * x - curve["b"]) % p == 0


def negate(point: Point, curve: dict[str, int]) -> Point:
    if point is None:
        return None
    return point[0], (-point[1]) % curve["p"]


def add(left: Point, right: Point, curve: dict[str, int]) -> Point:
    if left is None:
        return right
    if right is None:
        return left
    p = curve["p"]
    x1, y1 = left
    x2, y2 = right
    if x1 == x2 and (y1 + y2) % p == 0:
        return None
    if left == right:
        if y1 == 0:
            return None
        slope = (3 * x1 * x1 + curve["a"]) * pow(2 * y1, -1, p) % p
    else:
        slope = (y2 - y1) * pow((x2 - x1) % p, -1, p) % p
    x3 = (slope * slope - x1 - x2) % p
    y3 = (slope * (x1 - x3) - y1) % p
    result = (x3, y3)
    if not on_curve(result, curve):
        raise AssertionError("independent affine addition produced an off-curve point")
    return result


def scalar_mul(scalar: int, point: Point, curve: dict[str, int]) -> Point:
    result: Point = None
    addend = point
    while scalar:
        if scalar & 1:
            result = add(result, addend, curve)
        addend = add(addend, addend, curve)
        scalar >>= 1
    return result


def replay(
    relation: dict[str, Any], witness: dict[str, Any], curve: dict[str, int]
) -> Point:
    indices = witness["indices"]
    signs = witness["signs"]
    if len(indices) != 8 or len(signs) != 8:
        raise AssertionError("witness must contain eight indices and signs")
    total: Point = None
    for slot_index, (index, sign) in enumerate(zip(indices, signs, strict=True)):
        points = relation["slots"][slot_index]["points"]
        if not isinstance(index, int) or not 0 <= index < len(points):
            raise AssertionError("witness selector is outside the public slot domain")
        point: Point = as_point(points[index])
        if sign:
            point = negate(point, curve)
        total = add(total, point, curve)
    return total


def paths_for(study: Path, base_size: int, kind: str) -> dict[str, Path]:
    root = study / "results" / "kummer-tensor-git-only-20261129"
    case = f"prime31-w8-b{base_size}-{kind}-00"
    return {
        "input": root / f"b{base_size}-inputs" / f"{case}.json",
        "tensor": root / f"b{base_size}-tensor-{kind}-00" / f"{case}.tensor.json",
        "generic": root / f"b{base_size}-generic-{kind}-00" / f"{case}.generic.json",
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path)
    arguments = parser.parse_args()

    study = Path(__file__).resolve().parent
    evidence: dict[str, str] = {}
    cases: list[dict[str, Any]] = []
    points_checked = 0
    witnesses_replayed = 0
    mutations_rejected = 0
    support_bindings: dict[int, dict[str, Any]] = {}

    for base_size in BASE_SIZES:
        support_bindings[base_size] = {}
        for kind in KINDS:
            paths = paths_for(study, base_size, kind)
            records = {name: load(path) for name, path in paths.items()}
            for name, path in paths.items():
                if not path.is_file():
                    raise SystemExit(f"missing {name} evidence: {path}")
                evidence[str(path.relative_to(study))] = sha256(path)

            relation = records["input"]
            tensor = records["tensor"]
            generic = records["generic"]
            curve = {key: int(relation["curve"][key]) for key in EXPECTED_CURVE}
            if curve != EXPECTED_CURVE:
                raise SystemExit(f"B{base_size} {kind}: unexpected curve {curve}")
            if relation["schema"] != "prime31.selector-relation/v1":
                raise SystemExit("unexpected relation schema")
            if len(relation["slots"]) != 8:
                raise SystemExit("relation does not contain eight slots")
            if any(len(slot["points"]) != base_size for slot in relation["slots"]):
                raise SystemExit("slot domain length does not match held-out base size")

            target = as_point(relation["target"])
            if not on_curve(target, curve):
                raise SystemExit("held-out target is off curve")
            points_checked += 1
            for slot in relation["slots"]:
                seen: set[tuple[int, int]] = set()
                for raw_point in slot["points"]:
                    point = as_point(raw_point)
                    if not on_curve(point, curve):
                        raise SystemExit("held-out slot contains an off-curve point")
                    if point in seen:
                        raise SystemExit("held-out slot repeats a point")
                    seen.add(point)
                    points_checked += 1

            if scalar_mul(curve["order"], target, curve) is not None:
                raise SystemExit("held-out target is outside the declared prime-order group")

            case_checks = {
                "case_ids_match": relation["case_id"] == tensor["case_id"] == generic["case_id"],
                "schemas_match": tensor["schema"] == "prime31.kummer-tensor-run/v1"
                and generic["schema"] == "prime31.signed-mitm-control/v1",
                "base_sizes_match": tensor["base_size"] == generic["base_size"] == base_size,
                "topology_frozen": tensor["topology_canonical"] == EXPECTED_TOPOLOGY,
                "query_targets_match": as_point(tensor["query"]["target"]) == target
                and as_point(generic["query"]["target"]) == target,
                "candidate_positive_and_replayed": tensor["query"]["relation_present"]
                and tensor["query"]["replay_ok"],
                "control_positive_and_replayed": generic["query"]["relation_present"]
                and generic["query"]["replay_ok"],
                "generic_projection_matches": all(
                    half["candidate_projection_equal"] for half in generic["halves"]
                ),
            }
            if not all(case_checks.values()):
                raise SystemExit(f"B{base_size} {kind} binding failure: {case_checks}")

            backend_witnesses: dict[str, Any] = {}
            for backend, report in (("tensor", tensor), ("generic", generic)):
                witness = report["query"].get("witness")
                if witness is None:
                    raise SystemExit(f"B{base_size} {kind} {backend}: missing witness")
                obtained = replay(relation, witness, curve)
                if obtained != target:
                    raise SystemExit(
                        f"B{base_size} {kind} {backend}: independent replay mismatch"
                    )
                witnesses_replayed += 1
                backend_witnesses[backend] = {
                    "indices": witness["indices"],
                    "signs": witness["signs"],
                    "independent_replay_ok": True,
                }

                changed = {"indices": list(witness["indices"]), "signs": list(witness["signs"])}
                mutation_rejected = False
                for slot_index in range(8):
                    changed["signs"][slot_index] = not changed["signs"][slot_index]
                    if replay(relation, changed, curve) != target:
                        mutation_rejected = True
                        break
                    changed["signs"][slot_index] = not changed["signs"][slot_index]
                if not mutation_rejected:
                    raise SystemExit("all one-sign witness mutations unexpectedly survived")
                mutations_rejected += 1

            tensor_supports = [
                (message["slots"], message["unique_entries"], message["support_sha256"])
                for message in tensor["messages"]
                if len(message["slots"]) == 4
            ]
            generic_supports = [
                (
                    half["slots"],
                    half["distinct_affine_states"],
                    half["support_sha256"],
                    half["kummer_projection_entries"],
                )
                for half in generic["halves"]
            ]
            support_bindings[base_size][kind] = {
                "tensor": tensor_supports,
                "generic": generic_supports,
            }
            cases.append(
                {
                    "base_size": base_size,
                    "kind": kind,
                    "case_id": relation["case_id"],
                    "checks": case_checks,
                    "witnesses": backend_witnesses,
                }
            )

        natural = support_bindings[base_size]["natural"]
        planted = support_bindings[base_size]["planted"]
        if natural != planted:
            raise SystemExit(f"B{base_size}: supposedly reusable supports depend on target")

        root = study / "results" / "kummer-tensor-git-only-20261129"
        dd_path = (
            root
            / f"b{base_size}-dd-run-natural-00"
            / f"prime31-w8-b{base_size}-natural-00.dd-run.json"
        )
        dd = load(dd_path)
        evidence[str(dd_path.relative_to(study))] = sha256(dd_path)
        tensor_natural = load(paths_for(study, base_size, "natural")["tensor"])
        expected_terminals = [tensor_natural["left_entries"], tensor_natural["right_entries"]]
        for half_index, half in enumerate(dd["halves"]):
            selected = half["selected"]
            checks = {
                "single_frozen_order": half["orders_scored"] == 1 and len(half["orders"]) == 1,
                "order_matches_amendment": selected["slots"] == EXPECTED_DD_ORDERS[half_index],
                "development_control_not_reopened": not selected["control_executed"]
                and selected["control_words"] == 0
                and selected["control_mismatches"] == 0,
                "terminal_support_matches_tensor": selected["unique_terminals"]
                == expected_terminals[half_index],
            }
            if not all(checks.values()):
                raise SystemExit(f"B{base_size} DD binding failure: {checks}")

    report = {
        "schema": "prime31.kummer-tensor-independent-holdout-replay/v1",
        "implementation": "standalone Python integer affine arithmetic",
        "imports_candidate_code": False,
        "base_sizes": list(BASE_SIZES),
        "cases_checked": len(cases),
        "public_curve_points_checked": points_checked,
        "witnesses_replayed": witnesses_replayed,
        "mutated_witnesses_rejected": mutations_rejected,
        "target_independent_supports": True,
        "dd_terminal_supports_match": True,
        "all_checks_pass": True,
        "cases": cases,
        "evidence_sha256": dict(sorted(evidence.items())),
        "claim_boundary": "independent correctness replay; not a performance or lower-bound certificate",
        "pcc": "unverified",
    }
    rendered = json.dumps(report, indent=2) + "\n"
    if arguments.output:
        arguments.output.write_text(rendered, encoding="utf-8")
    else:
        print(rendered, end="")


if __name__ == "__main__":
    main()
