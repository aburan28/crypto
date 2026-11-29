#!/usr/bin/env python3
"""Independent bounded validator for PKM auxiliary-isogeny certificates.

This validator deliberately does not import the Rust producer.  For the small
public fixture it recounts E_aux(F_p), repeats the group arithmetic, reconstructs
the Velu chain, exhausts every field preimage of the terminal x-coordinate,
checks target lifts and signed relation recovery, and evaluates the exported
msolve system.  It is a producer-side self-check, not a PCC verdict.
"""

from __future__ import annotations

import argparse
import copy
import hashlib
import json
import re
import subprocess
import sys
from pathlib import Path
from typing import Any


SCHEMA = "pkm-aux-isogeny-certificate/v1"
VALIDATION_SCHEMA = "pkm-aux-isogeny-certificate-validation/v1"


class CertificateError(ValueError):
    """A deterministic certificate rejection."""


def require(condition: bool, message: str) -> None:
    if not condition:
        raise CertificateError(message)


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    return sha256_bytes(path.read_bytes())


def read_json(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"))


def bound_path(base: Path, binding: dict[str, Any], label: str) -> Path:
    path = (base / binding["path"]).resolve()
    require(path.is_file(), f"{label}: missing file {path}")
    require(sha256_file(path) == binding["sha256"], f"{label}: SHA-256 mismatch")
    return path


def is_prime(n: int) -> bool:
    if n < 2:
        return False
    d = 2
    while d * d <= n:
        if n % d == 0:
            return n == d
        d += 1
    return True


Point = tuple[int, int] | None


def point(obj: dict[str, int]) -> Point:
    return (obj["x"], obj["y"])


def point_obj(value: Point) -> dict[str, int]:
    require(value is not None, "point at infinity where affine point required")
    return {"x": value[0], "y": value[1]}


def nonsingular(a: int, b: int, p: int) -> bool:
    return (4 * a * a * a + 27 * b * b) % p != 0


def on_curve(value: Point, a: int, b: int, p: int) -> bool:
    if value is None:
        return True
    x, y = value
    return y * y % p == (x * x * x + a * x + b) % p


def add(left: Point, right: Point, a: int, p: int) -> Point:
    if left is None:
        return right
    if right is None:
        return left
    x1, y1 = left
    x2, y2 = right
    if x1 == x2 and (y1 + y2) % p == 0:
        return None
    if left == right:
        require(y1 % p != 0, "doubling 2-torsion should be infinity")
        slope = (3 * x1 * x1 + a) * pow(2 * y1 % p, -1, p) % p
    else:
        slope = (y2 - y1) * pow((x2 - x1) % p, -1, p) % p
    x3 = (slope * slope - x1 - x2) % p
    y3 = (slope * (x1 - x3) - y1) % p
    return (x3, y3)


def mul(value: Point, scalar: int, a: int, p: int) -> Point:
    out: Point = None
    base = value
    while scalar:
        if scalar & 1:
            out = add(out, base, a, p)
        base = add(base, base, a, p)
        scalar >>= 1
    return out


def count_points(a: int, b: int, p: int) -> int:
    return 1 + sum(
        1
        for x in range(p)
        for y in range(p)
        if y * y % p == (x * x * x + a * x + b) % p
    )


def velu_point(value: Point, xi: int, tau: int, p: int) -> Point:
    if value is None or value[0] == xi:
        return None
    x, y = value
    inverse = pow((x - xi) % p, -1, p)
    return (
        (x + tau * inverse) % p,
        y * (1 - tau * inverse * inverse) % p,
    )


def eval_coefficients(coefficients: list[int], x: int, p: int) -> int:
    return sum(c * pow(x, degree, p) for degree, c in enumerate(coefficients)) % p


def map_x(step: dict[str, Any], x: int, p: int) -> int:
    numerator = eval_coefficients(step["x_map"]["numerator_coefficients_ascending"], x, p)
    denominator = eval_coefficients(step["x_map"]["denominator_coefficients_ascending"], x, p)
    require(denominator != 0, f"map {step['index']}: pole evaluated")
    return numerator * pow(denominator, -1, p) % p


def roots_for_rhs(rhs: int, p: int) -> list[int]:
    return [y for y in range(p) if y * y % p == rhs % p]


TERM_RE = re.compile(r"\*x(?P<index>[0-9]+)(?:\^(?P<power>[0-9]+))?")


Polynomial = dict[tuple[int, ...], int]


def poly_constant(n: int, value: int, p: int) -> Polynomial:
    return {} if value % p == 0 else {(0,) * n: value % p}


def poly_variable(n: int, index: int) -> Polynomial:
    exponent = [0] * n
    exponent[index] = 1
    return {tuple(exponent): 1}


def poly_add(left: Polynomial, right: Polynomial, p: int) -> Polynomial:
    out = dict(left)
    for exponent, coefficient in right.items():
        out[exponent] = (out.get(exponent, 0) + coefficient) % p
        if out[exponent] == 0:
            del out[exponent]
    return out


def poly_scale(value: Polynomial, scalar: int, p: int) -> Polynomial:
    return {
        exponent: coefficient * scalar % p
        for exponent, coefficient in value.items()
        if coefficient * scalar % p
    }


def poly_sub(left: Polynomial, right: Polynomial, p: int) -> Polynomial:
    return poly_add(left, poly_scale(right, -1, p), p)


def poly_mul(left: Polynomial, right: Polynomial, p: int) -> Polynomial:
    out: Polynomial = {}
    for left_exp, left_coefficient in left.items():
        for right_exp, right_coefficient in right.items():
            exponent = tuple(a + b for a, b in zip(left_exp, right_exp))
            out[exponent] = (out.get(exponent, 0) + left_coefficient * right_coefficient) % p
            if out[exponent] == 0:
                del out[exponent]
    return out


def expected_s3(n: int, x1_index: int, x2_index: int, x3: int, a: int, b: int, p: int) -> Polynomial:
    x1 = poly_variable(n, x1_index)
    x2 = poly_variable(n, x2_index)
    x3_poly = poly_constant(n, x3, p)
    difference = poly_sub(x1, x2, p)
    t1 = poly_mul(poly_mul(difference, difference, p), poly_mul(x3_poly, x3_poly, p), p)
    total = poly_add(x1, x2, p)
    product = poly_mul(x1, x2, p)
    inner = poly_add(
        poly_mul(total, poly_add(product, poly_constant(n, a, p), p), p),
        poly_constant(n, 2 * b, p),
        p,
    )
    t2 = poly_scale(poly_mul(inner, x3_poly, p), -2, p)
    q = poly_sub(product, poly_constant(n, a, p), p)
    t3 = poly_sub(poly_mul(q, q, p), poly_scale(total, 4 * b, p), p)
    return poly_add(poly_add(t1, t2, p), t3, p)


def expected_tower_equation(
    n: int,
    current_index: int,
    next_index: int | None,
    terminal_x: int,
    xi: int,
    tau: int,
    p: int,
) -> Polynomial:
    current = poly_variable(n, current_index)
    next_value = poly_variable(n, next_index) if next_index is not None else poly_constant(n, terminal_x, p)
    denominator = poly_sub(current, poly_constant(n, xi, p), p)
    numerator = poly_add(
        poly_sub(poly_mul(current, current, p), poly_scale(current, xi, p), p),
        poly_constant(n, tau, p),
        p,
    )
    return poly_sub(poly_mul(next_value, denominator, p), numerator, p)


def parse_and_evaluate_msolve(
    path: Path, solution: list[int]
) -> tuple[list[str], int, list[Polynomial]]:
    lines = path.read_text(encoding="utf-8").strip().splitlines()
    require(len(lines) >= 3, "msolve: truncated input")
    variables = lines[0].split(",")
    p = int(lines[1])
    require(len(solution) == len(variables), "msolve: solution width mismatch")
    polynomials = "\n".join(lines[2:]).split(",")
    polynomials = [entry.strip() for entry in polynomials if entry.strip()]
    parsed: list[Polynomial] = []
    for poly_index, polynomial in enumerate(polynomials):
        total = 0
        terms: Polynomial = {}
        for term in polynomial.split("+"):
            parts = term.split("*")
            coefficient = int(parts[0]) % p
            value = coefficient
            exponent = [0] * len(solution)
            for match in TERM_RE.finditer("*" + "*".join(parts[1:])):
                index = int(match.group("index"))
                power = int(match.group("power") or "1")
                require(index < len(solution), f"msolve: x{index} outside solution")
                exponent[index] += power
                value = value * pow(solution[index], power, p) % p
            total = (total + value) % p
            key = tuple(exponent)
            terms[key] = (terms.get(key, 0) + coefficient) % p
            if terms[key] == 0:
                del terms[key]
        require(total == 0, f"msolve: polynomial {poly_index} rejects solution")
        parsed.append(terms)
    return variables, p, parsed


def validate(certificate: dict[str, Any], certificate_path: Path, source_root: Path | None) -> list[str]:
    checks: list[str] = []
    require(certificate.get("schema") == SCHEMA, "schema: wrong version")
    require(certificate.get("standing") == "pcc:unverified", "standing: must remain unverified")
    require(
        certificate.get("authority")
        == "companion artifact; not a PCC verdict, ledger record, or general map proof",
        "authority: incorrect",
    )
    checks.extend(["schema", "standing", "authority"])

    base = certificate_path.parent
    bound_path(base, certificate["schema_binding"], "schema binding")
    row_path = bound_path(base, certificate["producer"]["row"], "producer row")
    ms_path = bound_path(base, certificate["msolve"]["system"], "msolve system")
    sol_path = bound_path(base, certificate["msolve"]["solution"], "msolve solution")
    checks.extend(["schema_hash", "producer_row_hash", "ms_hash", "solution_hash"])

    if source_root is not None:
        source_path = bound_path(source_root, certificate["producer"]["source"], "producer source")
        lock_path = bound_path(source_root, certificate["producer"]["lock"], "producer lock")
        require(source_path.is_file() and lock_path.is_file(), "source custody: bound files missing")
        revision = subprocess.run(
            ["git", "-C", str(source_root), "rev-parse", "HEAD"],
            check=True,
            text=True,
            capture_output=True,
        ).stdout.strip()
        require(revision == certificate["producer"]["revision"], "source custody: revision mismatch")
        checks.extend(["source_hash", "lock_hash", "source_revision"])

    row = read_json(row_path)
    sol = read_json(sol_path)
    p = certificate["field"]["p"]
    require(is_prime(p), "field: p is not prime")
    require(p <= 1_000_000, "field: bounded validator limit exceeded")
    require(row["p"] == p == sol["p"], "field: producer or solution p mismatch")
    require(row["schema"] == "pkm-system-export/v1", "producer row: wrong schema")
    require(row["kind"] == "isogeny" and row["control"] == "tower", "producer row: wrong arm")
    require(row["export_sha256"] == certificate["msolve"]["system"]["sha256"], "producer row: ms hash mismatch")
    require(sol["ms_sha256"] == row["export_sha256"], "solution: ms hash mismatch")
    checks.extend(["prime_field", "producer_row_identity", "producer_ms_join"])

    auxiliary = certificate["auxiliary_curve"]
    target = certificate["target_curve"]
    aa, ab = auxiliary["a"] % p, auxiliary["b"] % p
    ta, tb = target["a"] % p, target["b"] % p
    require(nonsingular(aa, ab, p), "auxiliary curve: singular")
    require(nonsingular(ta, tb, p), "target curve: singular")
    require(count_points(aa, ab, p) == auxiliary["order"], "auxiliary curve: exact order mismatch")
    require(row["tower"]["aux_a"] == aa and row["tower"]["aux_b"] == ab, "producer row: auxiliary curve mismatch")
    require(row["tower"]["aux_order"] == auxiliary["order"], "producer row: auxiliary order mismatch")
    require(row["curve"] == {"a": ta, "b": tb}, "producer row: target curve mismatch")
    checks.extend(["curve_nonsingularity", "auxiliary_exact_order", "producer_curve_join"])

    q = point(certificate["kernel"]["generator"])
    r = point(certificate["coset"]["representative"])
    require(on_curve(q, aa, ab, p), "kernel: generator off auxiliary curve")
    require(on_curve(r, aa, ab, p), "coset: representative off auxiliary curve")
    order = certificate["kernel"]["order"]
    require(order == row["V_size"] == row["tower"]["v"].__len__(), "kernel: order/fibre size mismatch")
    require(mul(q, order, aa, p) is None, "kernel: generator order does not divide declared order")
    for divisor in range(1, order):
        if order % divisor == 0:
            require(mul(q, divisor, aa, p) is not None, "kernel: generator order is not exact")
    subgroup = [mul(q, k, aa, p) for k in range(order)]
    require(mul(r, 2, aa, p) not in subgroup, "coset: 2R lies in <Q>")
    require(row["tower"]["kernel_generator"] == point_obj(q), "producer row: kernel generator mismatch")
    require(row["tower"]["coset_representative"] == point_obj(r), "producer row: coset representative mismatch")
    checks.extend(["kernel_exact_order", "coset_separation", "producer_kernel_join"])

    coset_points = [add(r, multiple, aa, p) for multiple in subgroup]
    require(all(value is not None for value in coset_points), "fiber: infinity in coset")
    coset_objects = [point_obj(value) for value in coset_points]
    abscissae = [value["x"] for value in coset_objects]
    fiber = certificate["fiber"]
    require(fiber["expected_size"] == order, "fiber: expected size mismatch")
    require(fiber["auxiliary_points"] == coset_objects, "fiber: auxiliary coset points mismatch")
    require(fiber["abscissae"] == abscissae, "fiber: abscissae mismatch")
    require(row["tower"]["v"] == abscissae, "producer row: fibre mismatch")
    require(len(set(abscissae)) == order, "fiber: repeated abscissa")
    checks.extend(["fiber_coset_enumeration", "fiber_distinct", "producer_fiber_join"])

    current_a, current_b = aa, ab
    current_q, current_r = q, r
    require(len(certificate["maps"]) == row["t"], "maps: length does not equal tower height")
    for index, step in enumerate(certificate["maps"]):
        require(step["index"] == index and step["degree"] == 2, f"map {index}: index or degree mismatch")
        require(step["domain_curve"] == {"model": "short-weierstrass:y^2=x^3+a*x+b", "a": current_a, "b": current_b}, f"map {index}: domain mismatch")
        kernel_point = mul(current_q, 1 << (len(certificate["maps"]) - 1 - index), current_a, p)
        require(kernel_point is not None and kernel_point[1] == 0, f"map {index}: kernel is not rational 2-torsion")
        xi = kernel_point[0]
        tau = (3 * xi * xi + current_a) % p
        require(step["kernel_point"] == point_obj(kernel_point), f"map {index}: kernel point mismatch")
        require(step["xi"] == xi and step["tau"] == tau, f"map {index}: xi/tau mismatch")
        require(tau != 0, f"map {index}: tau is zero, cleared equation can admit pole")
        expected_num = [tau, (-xi) % p, 1]
        expected_den = [(-xi) % p, 1]
        require(step["x_map"]["numerator_coefficients_ascending"] == expected_num, f"map {index}: numerator mismatch")
        require(step["x_map"]["denominator_coefficients_ascending"] == expected_den, f"map {index}: denominator mismatch")
        require(step["exceptional_denominator_roots"] == [xi], f"map {index}: exceptional root mismatch")
        require(step["saturation"]["policy"] == "reject-poles-before-clearing", f"map {index}: pole policy mismatch")
        next_q = velu_point(current_q, xi, tau, p)
        next_r = velu_point(current_r, xi, tau, p)
        next_a = (current_a - 5 * tau) % p
        next_b = (current_b - 7 * xi * tau) % p
        require(nonsingular(next_a, next_b, p), f"map {index}: singular codomain")
        require(on_curve(next_q, next_a, next_b, p), f"map {index}: Q image off codomain")
        require(on_curve(next_r, next_a, next_b, p), f"map {index}: R image off codomain")
        require(step["codomain_curve"] == {"model": "short-weierstrass:y^2=x^3+a*x+b", "a": next_a, "b": next_b}, f"map {index}: codomain mismatch")
        current_a, current_b, current_q, current_r = next_a, next_b, next_q, next_r
    checks.extend(["velu_chain_reconstruction", "rational_map_coefficients", "codomain_chain", "pole_policy"])

    terminal = certificate["terminal"]
    require(current_r is not None, "terminal: image is infinity")
    require(terminal["point"] == point_obj(current_r), "terminal: point mismatch")
    require(terminal["x_constraint"] == current_r[0], "terminal: x constraint mismatch")
    require(current_r[1] != 0 and mul(current_r, 2, current_a, p) is not None, "terminal: point is 2-torsion")
    checks.extend(["terminal_point", "terminal_non_2_torsion"])

    # Independent of auxiliary group enumeration: exhaust every field element
    # backwards through each rational x-map.
    backward = [terminal["x_constraint"]]
    for step in reversed(certificate["maps"]):
        prior = []
        for z in backward:
            prior.extend(x for x in range(p) if x not in step["exceptional_denominator_roots"] and map_x(step, x, p) == z)
        backward = sorted(set(prior))
    require(backward == sorted(abscissae), "fiber: backward exhaustive preimage differs from coset")
    for x0 in abscissae:
        x = x0
        for step in certificate["maps"]:
            require(x not in step["exceptional_denominator_roots"], "fiber: path hits denominator pole")
            x = map_x(step, x, p)
        require(x == terminal["x_constraint"], "fiber: path misses terminal x")
    checks.extend(["fiber_backward_exhaustion", "fiber_no_poles", "fiber_terminal_value"])

    expected_lifts = []
    columns: dict[str, tuple[int, int]] = {}
    for fiber_index, x in enumerate(abscissae):
        rhs = (x * x * x + ta * x + tb) % p
        roots = roots_for_rhs(rhs, p)
        if not roots:
            entry = {"fiber_index": fiber_index, "x": x, "rhs": rhs, "status": "non_residue", "points": []}
        else:
            canonical = min(roots)
            entries = []
            for sign, y in [("canonical", canonical), ("negative", (-canonical) % p)]:
                if entries and entries[-1]["y"] == y:
                    continue
                column_id = f"fb:{fiber_index}:x={x}:y={y}:{sign}"
                entries.append({"sign": sign, "y": y, "column_id": column_id})
                columns[column_id] = (x, y)
            entry = {"fiber_index": fiber_index, "x": x, "rhs": rhs, "status": "one" if len(entries) == 1 else "two", "points": entries}
        expected_lifts.append(entry)
    require(certificate["target_lifts"] == expected_lifts, "target lifts: table or column IDs mismatch")
    checks.extend(["target_lift_exhaustion", "target_column_ids"])

    solution = sol["solution"]
    variables, ms_p, parsed_polynomials = parse_and_evaluate_msolve(ms_path, solution)
    n_equations = len(parsed_polynomials)
    require(ms_p == p, "msolve: characteristic mismatch")
    require(variables == certificate["msolve"]["variables"] == sol["variables"], "msolve: variable list mismatch")
    require(n_equations == certificate["msolve"]["n_equations"] == sol["n_equations"], "msolve: equation count mismatch")
    require(sol["n_vars"] == len(variables), "msolve: variable count mismatch")
    summand_indices = certificate["msolve"]["summand_x_variable_indices"]
    require(len(summand_indices) == 2, "msolve semantics: bounded validator requires m=2")
    expected_polynomials = [expected_s3(len(variables), summand_indices[0], summand_indices[1], row["x_r"], ta, tb, p)]
    tower_height = len(certificate["maps"])
    for base in summand_indices:
        for index, step in enumerate(certificate["maps"]):
            expected_polynomials.append(
                expected_tower_equation(
                    len(variables),
                    base + index,
                    base + index + 1 if index + 1 < tower_height else None,
                    terminal["x_constraint"],
                    step["xi"],
                    step["tau"],
                    p,
                )
            )
    require(parsed_polynomials == expected_polynomials, "msolve semantics: polynomial system differs from certified S3 plus tower")
    checks.extend(["msolve_parse", "msolve_solution_evaluation", "msolve_metadata", "msolve_semantic_system"])

    relation = certificate["planted_relation"]
    target_point = point(relation["target_point"])
    require(target_point is not None and on_curve(target_point, ta, tb, p), "relation: target point off curve")
    require(target_point[0] == row["x_r"], "relation: target x differs from producer row")
    summand_points: list[Point] = []
    for summand in relation["summands"]:
        require(summand["column_id"] in columns, "relation: unknown factor-base column")
        expected_point = columns[summand["column_id"]]
        require((summand["x"], summand["y"]) == expected_point, "relation: column/point mismatch")
        summand_points.append(expected_point)
    total: Point = None
    for summand in summand_points:
        total = add(total, summand, ta, p)
    require(total == target_point, "relation: signed points do not add to target")
    require([solution[index] for index in summand_indices] == [value[0] for value in summand_points if value is not None], "relation: msolve x witnesses differ from signed columns")
    checks.extend(["signed_relation", "relation_producer_target", "relation_msolve_join"])
    return checks


def mutation_cases(
    certificate: dict[str, Any], source_bound: bool
) -> list[tuple[str, dict[str, Any]]]:
    cases = []
    mutated = copy.deepcopy(certificate)
    mutated["terminal"]["point"]["y"] += 1
    cases.append(("terminal_y", mutated))
    mutated = copy.deepcopy(certificate)
    mutated["maps"][0]["x_map"]["numerator_coefficients_ascending"][0] += 1
    cases.append(("map_numerator", mutated))
    mutated = copy.deepcopy(certificate)
    mutated["fiber"]["abscissae"][1] = mutated["fiber"]["abscissae"][0]
    cases.append(("duplicate_fiber", mutated))
    mutated = copy.deepcopy(certificate)
    mutated["target_lifts"][0]["points"][0]["column_id"] += ":mutant"
    cases.append(("column_id", mutated))
    mutated = copy.deepcopy(certificate)
    mutated["msolve"]["system"]["sha256"] = "0" * 64
    cases.append(("ms_hash", mutated))
    mutated = copy.deepcopy(certificate)
    mutated["msolve"]["summand_x_variable_indices"] = [1, 2]
    cases.append(("ms_semantics", mutated))
    mutated = copy.deepcopy(certificate)
    mutated["maps"][0]["saturation"]["policy"] = "ignore-poles"
    cases.append(("pole_policy", mutated))
    if source_bound:
        mutated = copy.deepcopy(certificate)
        mutated["producer"]["source"]["sha256"] = "0" * 64
        cases.append(("source_hash", mutated))
    return cases


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("certificate", type=Path)
    parser.add_argument("--source-root", type=Path)
    parser.add_argument("--self-test", action="store_true")
    parser.add_argument("--json", action="store_true")
    args = parser.parse_args()
    certificate_path = args.certificate.resolve()
    certificate = read_json(certificate_path)
    try:
        checks = validate(certificate, certificate_path, args.source_root.resolve() if args.source_root else None)
    except (CertificateError, KeyError, TypeError, ValueError, subprocess.CalledProcessError) as error:
        output = {"schema": VALIDATION_SCHEMA, "status": "reject", "error": str(error), "standing": "pcc:unverified"}
        print(json.dumps(output, sort_keys=True) if args.json else f"REJECT: {error}")
        return 1

    mutations = []
    if args.self_test:
        for name, mutated in mutation_cases(certificate, args.source_root is not None):
            try:
                validate(mutated, certificate_path, args.source_root.resolve() if args.source_root else None)
            except (CertificateError, KeyError, TypeError, ValueError, subprocess.CalledProcessError) as error:
                mutations.append({"name": name, "status": "rejected", "reason": str(error)})
            else:
                mutations.append({"name": name, "status": "accepted_invalid"})
        require(all(item["status"] == "rejected" for item in mutations), "self-test: a mutation was accepted")
    output = {
        "schema": VALIDATION_SCHEMA,
        "status": "pass",
        "standing": "pcc:unverified",
        "certificate_sha256": sha256_file(certificate_path),
        "checks_passed": len(checks),
        "checks": checks,
        "mutations": mutations,
    }
    print(json.dumps(output, indent=2, sort_keys=True) if args.json else f"PASS: {len(checks)} checks; {len(mutations)} mutations rejected")
    return 0


if __name__ == "__main__":
    sys.exit(main())
