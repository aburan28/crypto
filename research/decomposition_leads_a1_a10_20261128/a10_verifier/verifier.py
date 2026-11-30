#!/usr/bin/env python3
"""Verify A10 finite-field IR bindings and solver witnesses.

This is correctness infrastructure, not a solver and not a benchmark harness.
All reports remain pcc:unverified until an independent verifier with standing
checks the corresponding artifacts.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import re
import sys
from pathlib import Path
from typing import Any, Optional


IR_SCHEMA = "a10.finite-field-polynomial-ir/v1"
RESULT_SCHEMA = "a10.solver-result/v1"
UNSAT_RECEIPT_SCHEMA = "a10.unsat-replay/v1"
ARMS = ["f4-native", "msolve", "mutantxl", "cdcl-t-fp", "minrank"]
NAME_RE = re.compile(r"^[A-Za-z][A-Za-z0-9_]*$")


class VerificationError(ValueError):
    """A stable machine-readable verifier rejection."""

    def __init__(self, code: str, message: str):
        super().__init__(message)
        self.code = code
        self.message = message


def sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def load_json_bytes(data: bytes, label: str) -> dict[str, Any]:
    try:
        value = json.loads(data.decode("utf-8"))
    except (UnicodeDecodeError, json.JSONDecodeError) as exc:
        raise VerificationError("JSON", f"{label} is not valid UTF-8 JSON: {exc}") from exc
    if not isinstance(value, dict):
        raise VerificationError("JSON", f"{label} root must be an object")
    return value


def require_exact_keys(obj: dict[str, Any], required: set[str], optional: set[str], label: str) -> None:
    keys = set(obj)
    missing = required - keys
    extra = keys - required - optional
    if missing:
        raise VerificationError("SCHEMA", f"{label} missing keys: {sorted(missing)}")
    if extra:
        raise VerificationError("SCHEMA", f"{label} has unknown keys: {sorted(extra)}")


def require_int(value: Any, label: str) -> int:
    if isinstance(value, bool) or not isinstance(value, int):
        raise VerificationError("SCHEMA", f"{label} must be an integer")
    return value


def is_prime(n: int) -> bool:
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = 3
    while d * d <= n:
        if n % d == 0:
            return False
        d += 2
    return True


def validate_ir(ir: dict[str, Any]) -> list[str]:
    require_exact_keys(
        ir,
        {
            "schema",
            "source_binding",
            "field",
            "variables",
            "polynomials",
            "quadratization_links",
            "group_replay",
            "arm_contract",
        },
        set(),
        "IR",
    )
    if ir["schema"] != IR_SCHEMA:
        raise VerificationError("SCHEMA", f"unsupported IR schema: {ir['schema']!r}")

    source = ir["source_binding"]
    if not isinstance(source, dict):
        raise VerificationError("SCHEMA", "source_binding must be an object")
    require_exact_keys(source, {"label", "sha256", "byte_length"}, set(), "source_binding")
    if not isinstance(source["label"], str) or not source["label"]:
        raise VerificationError("SCHEMA", "source_binding.label must be non-empty")
    if not isinstance(source["sha256"], str) or not re.fullmatch(r"[0-9a-f]{64}", source["sha256"]):
        raise VerificationError("SCHEMA", "source_binding.sha256 must be lowercase SHA-256")
    if require_int(source["byte_length"], "source_binding.byte_length") < 0:
        raise VerificationError("SCHEMA", "source byte length must be non-negative")

    field = ir["field"]
    if not isinstance(field, dict):
        raise VerificationError("SCHEMA", "field must be an object")
    require_exact_keys(field, {"kind", "modulus"}, set(), "field")
    p = require_int(field["modulus"], "field.modulus")
    if field["kind"] != "prime" or p < 3 or not is_prime(p):
        raise VerificationError("FIELD", f"modulus {p} is not an odd prime")

    variables = ir["variables"]
    if not isinstance(variables, list) or not variables:
        raise VerificationError("SCHEMA", "variables must be a non-empty array")
    names: list[str] = []
    roles: dict[str, str] = {}
    for i, var in enumerate(variables):
        if not isinstance(var, dict):
            raise VerificationError("SCHEMA", f"variables[{i}] must be an object")
        require_exact_keys(var, {"name", "role"}, set(), f"variables[{i}]")
        name = var["name"]
        if not isinstance(name, str) or not NAME_RE.fullmatch(name):
            raise VerificationError("SCHEMA", f"invalid variable name: {name!r}")
        if var["role"] not in {"coordinate", "auxiliary", "tower", "selector"}:
            raise VerificationError("SCHEMA", f"invalid variable role for {name}")
        names.append(name)
        roles[name] = var["role"]
    if len(set(names)) != len(names):
        raise VerificationError("SCHEMA", "variable names are not unique")
    if names != sorted(names):
        raise VerificationError("CANONICAL", "variables must be sorted by name")

    polynomials = ir["polynomials"]
    if not isinstance(polynomials, list) or not polynomials:
        raise VerificationError("SCHEMA", "polynomials must be a non-empty array")
    poly_ids: list[str] = []
    for i, poly in enumerate(polynomials):
        if not isinstance(poly, dict):
            raise VerificationError("SCHEMA", f"polynomials[{i}] must be an object")
        require_exact_keys(poly, {"id", "terms"}, set(), f"polynomials[{i}]")
        pid = poly["id"]
        if not isinstance(pid, str) or not pid:
            raise VerificationError("SCHEMA", f"polynomials[{i}].id must be non-empty")
        poly_ids.append(pid)
        terms = poly["terms"]
        if not isinstance(terms, list) or not terms:
            raise VerificationError("SCHEMA", f"polynomial {pid} has no terms")
        powers_seen: list[tuple[int, ...]] = []
        for j, term in enumerate(terms):
            if not isinstance(term, dict):
                raise VerificationError("SCHEMA", f"{pid}.terms[{j}] must be an object")
            require_exact_keys(term, {"coefficient", "powers"}, set(), f"{pid}.terms[{j}]")
            coeff = require_int(term["coefficient"], f"{pid}.terms[{j}].coefficient")
            if not 0 <= coeff < p:
                raise VerificationError("CANONICAL", f"{pid} coefficient {coeff} is not reduced mod {p}")
            powers = term["powers"]
            if not isinstance(powers, list) or len(powers) != len(names):
                raise VerificationError("SCHEMA", f"{pid} power vector has wrong length")
            power_tuple = tuple(require_int(e, f"{pid}.terms[{j}].powers") for e in powers)
            if any(e < 0 for e in power_tuple):
                raise VerificationError("SCHEMA", f"{pid} has a negative exponent")
            powers_seen.append(power_tuple)
        if len(set(powers_seen)) != len(powers_seen):
            raise VerificationError("CANONICAL", f"{pid} has duplicate monomials")
        if powers_seen != sorted(powers_seen):
            raise VerificationError("CANONICAL", f"{pid} terms must be sorted by power vector")
    if len(set(poly_ids)) != len(poly_ids):
        raise VerificationError("SCHEMA", "polynomial ids are not unique")
    if poly_ids != sorted(poly_ids):
        raise VerificationError("CANONICAL", "polynomials must be sorted by id")

    links = ir["quadratization_links"]
    if not isinstance(links, list):
        raise VerificationError("SCHEMA", "quadratization_links must be an array")
    link_aux: list[str] = []
    for i, link in enumerate(links):
        if not isinstance(link, dict):
            raise VerificationError("SCHEMA", f"link {i} must be an object")
        require_exact_keys(link, {"aux", "left", "right"}, set(), f"link {i}")
        for key in ("aux", "left", "right"):
            if link[key] not in roles:
                raise VerificationError("SCHEMA", f"link {i} references unknown variable {link[key]!r}")
        if roles[link["aux"]] != "auxiliary":
            raise VerificationError("SCHEMA", f"link auxiliary {link['aux']} lacks auxiliary role")
        link_aux.append(link["aux"])
    if len(set(link_aux)) != len(link_aux) or link_aux != sorted(link_aux):
        raise VerificationError("CANONICAL", "quadratization links must have unique sorted auxiliaries")

    validate_group_contract(ir["group_replay"], set(names), p)

    contract = ir["arm_contract"]
    if not isinstance(contract, dict):
        raise VerificationError("SCHEMA", "arm_contract must be an object")
    require_exact_keys(
        contract,
        {"allowed_arms", "same_ir_bytes_required", "unsat_requires_replay"},
        set(),
        "arm_contract",
    )
    if contract["allowed_arms"] != ARMS:
        raise VerificationError("CONTRACT", "allowed arms or their canonical order changed")
    if contract["same_ir_bytes_required"] is not True or contract["unsat_requires_replay"] is not True:
        raise VerificationError("CONTRACT", "IR byte identity and UNSAT replay must both be required")

    return ["ir_schema", "prime_field", "canonical_variables", "canonical_polynomials", "links", "arm_contract"]


def validate_group_contract(contract: Any, names: set[str], p: int) -> None:
    if contract is None:
        return
    if not isinstance(contract, dict):
        raise VerificationError("SCHEMA", "group_replay must be an object or null")
    require_exact_keys(contract, {"curve", "summands", "target", "relation"}, set(), "group_replay")
    if contract["relation"] != "sum_equals_target":
        raise VerificationError("SCHEMA", "unsupported group replay relation")
    curve = contract["curve"]
    if not isinstance(curve, dict):
        raise VerificationError("SCHEMA", "group curve must be an object")
    require_exact_keys(curve, {"a", "b"}, set(), "group curve")
    a = require_int(curve["a"], "curve.a") % p
    b = require_int(curve["b"], "curve.b") % p
    if (4 * pow(a, 3, p) + 27 * pow(b, 2, p)) % p == 0:
        raise VerificationError("GROUP", "group replay curve is singular")
    if not isinstance(contract["summands"], list) or not contract["summands"]:
        raise VerificationError("SCHEMA", "group replay needs at least one summand")
    for i, point in enumerate(contract["summands"]):
        validate_point_spec(point, names, f"summand {i}")
    validate_point_spec(contract["target"], names, "target")


def validate_point_spec(point: Any, names: set[str], label: str) -> None:
    if not isinstance(point, dict):
        raise VerificationError("SCHEMA", f"{label} point must be an object")
    require_exact_keys(point, {"x", "y"}, set(), label)
    for coordinate in ("x", "y"):
        spec = point[coordinate]
        if not isinstance(spec, dict) or set(spec) not in ({"var"}, {"constant"}):
            raise VerificationError("SCHEMA", f"{label}.{coordinate} must select one var or constant")
        if "var" in spec and spec["var"] not in names:
            raise VerificationError("SCHEMA", f"{label}.{coordinate} names an unknown variable")
        if "constant" in spec:
            require_int(spec["constant"], f"{label}.{coordinate}.constant")


def check_source_binding(ir: dict[str, Any], source_bytes: bytes) -> list[str]:
    binding = ir["source_binding"]
    if len(source_bytes) != binding["byte_length"]:
        raise VerificationError(
            "SOURCE_LENGTH",
            f"source length {len(source_bytes)} != bound {binding['byte_length']}",
        )
    digest = sha256(source_bytes)
    if digest != binding["sha256"]:
        raise VerificationError("SOURCE_SHA256", f"source SHA-256 {digest} != bound {binding['sha256']}")
    return ["source_length", "source_sha256"]


def normalize_model(model: Any, names: list[str], p: int) -> dict[str, int]:
    if not isinstance(model, dict):
        raise VerificationError("MODEL", "SAT result requires a model object")
    if set(model) != set(names):
        missing = sorted(set(names) - set(model))
        extra = sorted(set(model) - set(names))
        raise VerificationError("MODEL", f"model key mismatch; missing={missing}, extra={extra}")
    normalized: dict[str, int] = {}
    for name in names:
        value = require_int(model[name], f"model.{name}")
        if not 0 <= value < p:
            raise VerificationError("MODEL", f"model.{name} is not reduced mod {p}")
        normalized[name] = value
    return normalized


def check_links(ir: dict[str, Any], model: dict[str, int], p: int) -> list[str]:
    for link in ir["quadratization_links"]:
        expected = model[link["left"]] * model[link["right"]] % p
        if model[link["aux"]] != expected:
            raise VerificationError(
                "QUADRATIZATION_LINK",
                f"{link['aux']}={model[link['aux']]} != {link['left']}*{link['right']}={expected}",
            )
    return ["quadratization_links"]


def evaluate_polynomial(poly: dict[str, Any], names: list[str], model: dict[str, int], p: int) -> int:
    total = 0
    for term in poly["terms"]:
        value = term["coefficient"]
        for name, exponent in zip(names, term["powers"]):
            value = value * pow(model[name], exponent, p) % p
        total = (total + value) % p
    return total


def check_model_equations(ir: dict[str, Any], model: dict[str, int], p: int) -> list[str]:
    names = [var["name"] for var in ir["variables"]]
    for poly in ir["polynomials"]:
        residue = evaluate_polynomial(poly, names, model, p)
        if residue != 0:
            raise VerificationError("POLYNOMIAL", f"{poly['id']} evaluates to {residue}, not zero")
    return ["polynomial_model"]


def check_minrank(
    ir: dict[str, Any],
    result: dict[str, Any],
    names: list[str],
    model: dict[str, int],
    p: int,
) -> list[str]:
    for poly in ir["polynomials"]:
        if any(sum(term["powers"]) > 2 for term in poly["terms"]):
            raise VerificationError(
                "MINRANK",
                f"{poly['id']} is not quadratic after the declared links",
            )
    artifact = result.get("minrank")
    if not isinstance(artifact, dict):
        raise VerificationError("MINRANK", "minrank arm requires a rank-one artifact")
    require_exact_keys(artifact, {"order", "vector", "matrix"}, set(), "minrank")
    order = ["$one", *names]
    if artifact["order"] != order:
        raise VerificationError("MINRANK", "rank-one variable order does not match the IR")
    vector = artifact["vector"]
    if not isinstance(vector, list) or len(vector) != len(order):
        raise VerificationError("MINRANK", "rank-one vector has wrong dimension")
    z = [require_int(v, "minrank.vector") for v in vector]
    if any(not 0 <= v < p for v in z):
        raise VerificationError("MINRANK", "rank-one vector is not reduced")
    expected_z = [1, *(model[name] for name in names)]
    if z != expected_z:
        raise VerificationError("MINRANK", "rank-one vector does not recover the model")
    matrix = artifact["matrix"]
    n = len(order)
    if not isinstance(matrix, list) or len(matrix) != n:
        raise VerificationError("MINRANK", "rank-one matrix has wrong row count")
    checked: list[list[int]] = []
    for row in matrix:
        if not isinstance(row, list) or len(row) != n:
            raise VerificationError("MINRANK", "rank-one matrix is not square")
        checked_row = [require_int(v, "minrank.matrix") for v in row]
        if any(not 0 <= v < p for v in checked_row):
            raise VerificationError("MINRANK", "rank-one matrix is not reduced")
        checked.append(checked_row)
    for i in range(n):
        for j in range(n):
            if checked[i][j] != z[i] * z[j] % p:
                raise VerificationError("MINRANK", f"matrix[{i}][{j}] is not z_i*z_j")
    for i in range(n):
        for j in range(i + 1, n):
            for k in range(n):
                for ell in range(k + 1, n):
                    minor = checked[i][k] * checked[j][ell] - checked[i][ell] * checked[j][k]
                    if minor % p != 0:
                        raise VerificationError("MINRANK", "a 2x2 minor is nonzero")
    return ["minrank_model_recovery", "minrank_rank_one"]


Point = Optional[tuple[int, int]]


def resolve_coordinate(spec: dict[str, Any], model: dict[str, int], p: int) -> int:
    if "var" in spec:
        return model[spec["var"]]
    return require_int(spec["constant"], "group constant") % p


def resolve_point(spec: dict[str, Any], model: dict[str, int], p: int) -> Point:
    return resolve_coordinate(spec["x"], model, p), resolve_coordinate(spec["y"], model, p)


def point_on_curve(point: Point, a: int, b: int, p: int) -> bool:
    if point is None:
        return True
    x, y = point
    return (y * y - (x * x * x + a * x + b)) % p == 0


def point_add(left: Point, right: Point, a: int, p: int) -> Point:
    if left is None:
        return right
    if right is None:
        return left
    x1, y1 = left
    x2, y2 = right
    if x1 == x2 and (y1 + y2) % p == 0:
        return None
    if left == right:
        if y1 % p == 0:
            return None
        slope = (3 * x1 * x1 + a) * pow(2 * y1, -1, p) % p
    else:
        slope = (y2 - y1) * pow((x2 - x1) % p, -1, p) % p
    x3 = (slope * slope - x1 - x2) % p
    y3 = (slope * (x1 - x3) - y1) % p
    return x3, y3


def check_group_replay(ir: dict[str, Any], model: dict[str, int], p: int) -> list[str]:
    contract = ir["group_replay"]
    if contract is None:
        return ["group_replay_not_requested"]
    a = contract["curve"]["a"] % p
    b = contract["curve"]["b"] % p
    summands = [resolve_point(spec, model, p) for spec in contract["summands"]]
    target = resolve_point(contract["target"], model, p)
    for point in [*summands, target]:
        if not point_on_curve(point, a, b, p):
            raise VerificationError("GROUP_POINT", f"point {point} is not on the bound curve")
    total: Point = None
    for point in summands:
        total = point_add(total, point, a, p)
    if total != target:
        raise VerificationError("GROUP_RELATION", f"summand total {total} != target {target}")
    return ["group_points", "group_relation"]


def check_unsat_artifacts(
    ir_digest: str,
    result: dict[str, Any],
    proof_bytes: Optional[bytes],
    receipt_bytes: Optional[bytes],
    checker_bytes: Optional[bytes],
) -> list[str]:
    claim = result.get("unsat_proof")
    if not isinstance(claim, dict) or proof_bytes is None or receipt_bytes is None or checker_bytes is None:
        raise VerificationError(
            "UNSAT_NOT_ADMITTED",
            "UNSAT needs proof, replay receipt, and independent checker bytes",
        )
    require_exact_keys(claim, {"format", "sha256", "replay_receipt_sha256"}, set(), "unsat_proof")
    if not isinstance(claim["format"], str) or not claim["format"]:
        raise VerificationError("UNSAT_NOT_ADMITTED", "UNSAT proof format is missing")
    if sha256(proof_bytes) != claim["sha256"]:
        raise VerificationError("UNSAT_NOT_ADMITTED", "UNSAT proof SHA-256 mismatch")
    if sha256(receipt_bytes) != claim["replay_receipt_sha256"]:
        raise VerificationError("UNSAT_NOT_ADMITTED", "UNSAT replay receipt SHA-256 mismatch")
    receipt = load_json_bytes(receipt_bytes, "UNSAT replay receipt")
    require_exact_keys(
        receipt,
        {"schema", "ir_sha256", "proof_sha256", "checker_sha256", "verdict"},
        set(),
        "UNSAT replay receipt",
    )
    if receipt["schema"] != UNSAT_RECEIPT_SCHEMA:
        raise VerificationError("UNSAT_NOT_ADMITTED", "wrong UNSAT replay receipt schema")
    if receipt["ir_sha256"] != ir_digest or receipt["proof_sha256"] != claim["sha256"]:
        raise VerificationError("UNSAT_NOT_ADMITTED", "UNSAT replay receipt is bound to other inputs")
    if receipt["checker_sha256"] != sha256(checker_bytes):
        raise VerificationError("UNSAT_NOT_ADMITTED", "UNSAT checker SHA-256 mismatch")
    if receipt["verdict"] != "PASS":
        raise VerificationError("UNSAT_NOT_ADMITTED", "UNSAT replay verdict is not PASS")
    return ["unsat_proof_hash", "unsat_checker_hash", "unsat_replay_receipt"]


def verify(
    ir_bytes: bytes,
    source_bytes: bytes,
    result_bytes: bytes,
    *,
    proof_bytes: Optional[bytes] = None,
    receipt_bytes: Optional[bytes] = None,
    checker_bytes: Optional[bytes] = None,
) -> dict[str, Any]:
    checks: list[str] = []
    try:
        ir = load_json_bytes(ir_bytes, "IR")
        checks.extend(validate_ir(ir))
        checks.extend(check_source_binding(ir, source_bytes))
        ir_digest = sha256(ir_bytes)

        result = load_json_bytes(result_bytes, "solver result")
        require_exact_keys(
            result,
            {"schema", "ir_sha256", "arm", "status"},
            {"model", "minrank", "unsat_proof"},
            "solver result",
        )
        if result["schema"] != RESULT_SCHEMA:
            raise VerificationError("SCHEMA", "unsupported solver result schema")
        if result["ir_sha256"] != ir_digest:
            raise VerificationError("IR_SHA256", "solver result is bound to different IR bytes")
        if result["arm"] not in ARMS:
            raise VerificationError("ARM", f"unsupported solver arm: {result['arm']!r}")
        checks.extend(["ir_sha256", "arm_contract"])

        status = result["status"]
        if status == "SAT":
            if "unsat_proof" in result:
                raise VerificationError("SCHEMA", "SAT result must not contain unsat_proof")
            p = ir["field"]["modulus"]
            names = [var["name"] for var in ir["variables"]]
            model = normalize_model(result.get("model"), names, p)
            checks.extend(check_links(ir, model, p))
            checks.extend(check_model_equations(ir, model, p))
            if result["arm"] == "minrank":
                checks.extend(check_minrank(ir, result, names, model, p))
            elif "minrank" in result:
                raise VerificationError("SCHEMA", "only minrank arm may contain a minrank artifact")
            checks.extend(check_group_replay(ir, model, p))
            return {
                "schema": "a10.verifier-report/v1",
                "verdict": "ADMITTED",
                "status": status,
                "arm": result["arm"],
                "ir_sha256": ir_digest,
                "checks": checks,
                "pcc": "unverified",
            }
        if status == "UNSAT":
            if "model" in result or "minrank" in result:
                raise VerificationError("SCHEMA", "UNSAT result must not contain a model or minrank artifact")
            checks.extend(check_unsat_artifacts(ir_digest, result, proof_bytes, receipt_bytes, checker_bytes))
            return {
                "schema": "a10.verifier-report/v1",
                "verdict": "ADMITTED",
                "status": status,
                "arm": result["arm"],
                "ir_sha256": ir_digest,
                "checks": checks,
                "pcc": "unverified",
            }
        if status == "UNKNOWN":
            raise VerificationError("UNKNOWN_NOT_ADMITTED", "UNKNOWN is never an exact solver result")
        raise VerificationError("SCHEMA", f"unsupported solver status: {status!r}")
    except VerificationError as exc:
        verdict = "NOT_ADMITTED" if exc.code.endswith("NOT_ADMITTED") else "INVALID"
        return {
            "schema": "a10.verifier-report/v1",
            "verdict": verdict,
            "error_code": exc.code,
            "message": exc.message,
            "checks": checks,
            "pcc": "unverified",
        }


def read_optional(path: Optional[Path]) -> Optional[bytes]:
    return None if path is None else path.read_bytes()


def main(argv: Optional[list[str]] = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ir", type=Path, required=True)
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--result", type=Path, required=True)
    parser.add_argument("--unsat-proof", type=Path)
    parser.add_argument("--unsat-receipt", type=Path)
    parser.add_argument("--unsat-checker", type=Path)
    args = parser.parse_args(argv)
    report = verify(
        args.ir.read_bytes(),
        args.source.read_bytes(),
        args.result.read_bytes(),
        proof_bytes=read_optional(args.unsat_proof),
        receipt_bytes=read_optional(args.unsat_receipt),
        checker_bytes=read_optional(args.unsat_checker),
    )
    print(json.dumps(report, sort_keys=True, separators=(",", ":")))
    if report["verdict"] == "ADMITTED":
        return 0
    if report["verdict"] == "NOT_ADMITTED":
        return 3
    return 2


if __name__ == "__main__":
    sys.exit(main())
