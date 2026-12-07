#!/usr/bin/env python3
"""Independent reconstruction for frozen Protocol 014."""

import argparse
import copy
import hashlib
import importlib.util
import itertools
import json
import sys
from pathlib import Path

PROTOCOL = "PRIMEFIELD-IC-ELLIPTIC-NORMAL-PAIR-PENCIL-DICKSON-014"
SCHEMA = "primefield-ic-elliptic-normal-pair-pencil-dickson/v1"
MASTER_HEX = "8e6b6c3cf6a7e982b167c36b40c17f1bcc3d58773566846c9d1859662f6c0399"
MASTER_LABEL = "isogeny-labs/crypto/primefield-ic/elliptic-normal-pair-pencil-dickson/014/2026-11-30/v1"
FIXTURES = (
    ("legacy", 31, 5, 10, (5, 10)),
    ("legacy", 61, 6, 29, (5, 10)),
    ("legacy", 101, 8, 15, (5, 10)),
    ("oos", 41, 1, 1, (20, 40)),
    ("oos", 181, 1, 1, (20,)),
    ("oos", 241, 1, 1, (20, 40)),
)


class Reject(Exception):
    pass


def require(condition, message):
    if not condition:
        raise Reject(message)


def load_residual_verifier():
    path = Path(__file__).parents[1] / "primefield_ic_elliptic_normal_residual_quintic_20261130" / "verify_result.py"
    spec = importlib.util.spec_from_file_location("protocol013_independent", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


Q13 = load_residual_verifier()
V11 = Q13.V
G = Q13.G


def blank_work():
    return {
        "pair_pencils": 0,
        "dependent_pairs": 0,
        "symbolic_division_failures": 0,
        "symbolic_additions": 0,
        "symbolic_multiplications": 0,
        "symbolic_inversions": 0,
        "polynomial_divisions": 0,
        "gcd_steps": 0,
        "factor_split_attempts": 0,
        "tested_parameters": 0,
        "gcd_root_parameters": 0,
        "infinity_parameters": 0,
        "filtered_leading_zero": 0,
        "quadratic_sqrt_calls": 0,
        "nonsplit_quadratics": 0,
        "repeated_quadratics": 0,
        "residual_root_pairs": 0,
        "recovery_inversions": 0,
        "base_hash_probes": 0,
        "replay_trials": 0,
        "replay_hits": 0,
        "duplicate_recoveries": 0,
        "max_f_degree": 0,
        "max_g_degree": 0,
        "max_gcd_degree": 0,
        "max_l_degree": 0,
        "max_m_degree": 0,
        "max_k_degree": 0,
        "total_f_coefficients": 0,
        "total_g_coefficients": 0,
        "total_gcd_coefficients": 0,
        "total_l_coefficients": 0,
        "total_m_coefficients": 0,
        "total_k_coefficients": 0,
    }


def clean(poly, p):
    result = [entry % p for entry in poly]
    while len(result) > 1 and result[-1] == 0:
        result.pop()
    return result


def zero(poly, p):
    return clean(poly, p) == [0]


def add_poly(left, right, p, work, minus=False):
    result = []
    for index in range(max(len(left), len(right))):
        x = left[index] if index < len(left) else 0
        y = right[index] if index < len(right) else 0
        result.append((x - y if minus else x + y) % p)
        work["symbolic_additions"] += 1
    return clean(result, p)


def negate_poly(poly, p):
    return clean([-entry for entry in poly], p)


def scale_poly(poly, scalar, p, work):
    result = []
    for entry in poly:
        result.append(entry * scalar % p)
        work["symbolic_multiplications"] += 1
    return clean(result, p)


def multiply_poly(left, right, p, work):
    result = [0] * (len(left) + len(right) - 1)
    for i, x in enumerate(left):
        for j, y in enumerate(right):
            result[i + j] = (result[i + j] + x * y) % p
            work["symbolic_multiplications"] += 1
            work["symbolic_additions"] += 1
    return clean(result, p)


def divide_poly(numerator, denominator, p, work):
    numerator, denominator = clean(numerator, p), clean(denominator, p)
    if zero(denominator, p):
        raise ZeroDivisionError("zero polynomial divisor")
    work["polynomial_divisions"] += 1
    if len(numerator) < len(denominator):
        return [0], numerator
    inverse = pow(denominator[-1], -1, p)
    work["symbolic_inversions"] += 1
    quotient = [0] * (len(numerator) - len(denominator) + 1)
    remainder = list(numerator)
    while len(remainder) >= len(denominator) and not zero(remainder, p):
        shift = len(remainder) - len(denominator)
        coefficient = remainder[-1] * inverse % p
        work["symbolic_multiplications"] += 1
        quotient[shift] = coefficient
        for j, value in enumerate(denominator):
            remainder[shift + j] = (remainder[shift + j] - coefficient * value) % p
            work["symbolic_multiplications"] += 1
            work["symbolic_additions"] += 1
        remainder = clean(remainder, p)
    return clean(quotient, p), clean(remainder, p)


def monic(poly, p, work):
    poly = clean(poly, p)
    if zero(poly, p):
        return [0]
    inverse = pow(poly[-1], -1, p)
    work["symbolic_inversions"] += 1
    return scale_poly(poly, inverse, p, work)


def gcd_poly(left, right, p, work):
    left, right = clean(left, p), clean(right, p)
    while not zero(right, p):
        _, remainder = divide_poly(left, right, p, work)
        work["gcd_steps"] += 1
        left, right = right, remainder
    return monic(left, p, work)


def power_poly(base, exponent, p, work, modulus=None):
    result, value = [1], clean(base, p)
    while exponent:
        if exponent & 1:
            result = multiply_poly(result, value, p, work)
            if modulus is not None:
                result = divide_poly(result, modulus, p, work)[1]
        exponent >>= 1
        if exponent:
            value = multiply_poly(value, value, p, work)
            if modulus is not None:
                value = divide_poly(value, modulus, p, work)[1]
    return clean(result, p)


def evaluate_poly(poly, value, p):
    result = 0
    for coefficient in reversed(poly):
        result = (result * value + coefficient) % p
    return result


def rational_roots(poly, p, work):
    original = monic(poly, p, work)
    if len(original) <= 1:
        return []
    xp = power_poly([0, 1], p, p, work, original)
    linear = gcd_poly(original, add_poly(xp, [0, 1], p, work, True), p, work)

    def split(factor):
        degree = len(factor) - 1
        if degree == 0:
            return []
        if degree == 1:
            work["symbolic_inversions"] += 1
            return [-factor[0] * pow(factor[1], -1, p) % p]
        for constant in range(p):
            work["factor_split_attempts"] += 1
            probe = power_poly([constant, 1], (p - 1) // 2, p, work, factor)
            probe = add_poly(probe, [1], p, work, True)
            left = gcd_poly(factor, probe, p, work)
            if 0 < len(left) - 1 < degree:
                right, remainder = divide_poly(factor, left, p, work)
                require(zero(remainder, p), "factor remainder")
                return split(monic(left, p, work)) + split(monic(right, p, work))
        raise Reject("linear factor split")

    roots = sorted(set(split(linear)))
    require(all(evaluate_poly(original, root, p) == 0 for root in roots), "false rational root")
    return roots


def add_xpoly(left, right, p, work, minus=False):
    result = []
    for index in range(max(len(left), len(right))):
        x = left[index] if index < len(left) else [0]
        y = right[index] if index < len(right) else [0]
        result.append(add_poly(x, y, p, work, minus))
    while len(result) > 1 and zero(result[-1], p):
        result.pop()
    return result


def multiply_xpoly(left, right, p, work):
    result = [[0] for _ in range(len(left) + len(right) - 1)]
    for i, x in enumerate(left):
        for j, y in enumerate(right):
            result[i + j] = add_poly(result[i + j], multiply_poly(x, y, p, work), p, work)
    while len(result) > 1 and zero(result[-1], p):
        result.pop()
    return result


def divide_x_linear(poly, root, p, work):
    if len(poly) <= 1:
        return [[0]], poly[0]
    carried = [[0] for _ in range(len(poly))]
    carried[-1] = poly[-1]
    for index in range(len(poly) - 2, -1, -1):
        carried[index] = add_poly(poly[index], scale_poly(carried[index + 1], root, p, work), p, work)
    return carried[1:], carried[0]


def pair_kernel(rows, p):
    reduced, pivots = V11.row_reduce(rows, p)
    if len(pivots) != 2:
        return None
    free = [column for column in range(4) if column not in pivots]
    basis = []
    for free_column in free:
        vector = [0, 0, 0, 0]
        vector[free_column] = 1
        for row_index in (1, 0):
            pivot = pivots[row_index]
            vector[pivot] = -sum(
                reduced[row_index][column] * vector[column]
                for column in range(pivot + 1, 4)
            ) % p
        basis.append(tuple(vector))
    return basis


def residual_binary_form(basis, target, p, a, b, selected_x, work):
    first, second = basis
    theta = [[first[index], second[index]] for index in range(4)]
    a1, a2, b0, b1 = theta
    r, s = target
    a0 = add_poly(
        add_poly(scale_poly(b0, s, p, work), scale_poly(b1, r * s % p, p, work), p, work),
        add_poly(scale_poly(a1, r, p, work), scale_poly(a2, r * r % p, p, work), p, work),
        p,
        work,
        True,
    )
    avec, bvec = [a0, a1, a2], [b0, b1]
    norm = add_xpoly(
        multiply_xpoly(avec, avec, p, work),
        multiply_xpoly([[b], [a], [0], [1]], multiply_xpoly(bvec, bvec, p, work), p, work),
        p,
        work,
        True,
    )
    quotient, remainders = norm, []
    for root in [r] + list(selected_x):
        quotient, remainder = divide_x_linear(quotient, root, p, work)
        remainders.append(clean(remainder, p))
    while len(quotient) < 3:
        quotient.append([0])
    require(len(quotient) <= 3, "residual degree")
    return clean(quotient[2], p), clean(quotient[1], p), clean(quotient[0], p), remainders


def dickson_polynomials(L, M, C, n, p, work):
    ln = power_poly(L, n, p, work)
    cn = power_poly(C, n, p, work)
    F = add_poly(cn, ln, p, work, True)
    previous, current = [2], negate_poly(M, p)
    cl = multiply_poly(C, L, p, work)
    for _ in range(2, n + 1):
        leading = multiply_poly(negate_poly(M, p), current, p, work)
        trailing = multiply_poly(cl, previous, p, work)
        previous, current = current, add_poly(leading, trailing, p, work, True)
    Rn = current if n else previous
    H = add_poly(Rn, scale_poly(ln, 2, p, work), p, work, True)
    common = gcd_poly(F, H, p, work)
    return F, H, common, rational_roots(common, p, work)


def sqrt_mod(value, p):
    value %= p
    if value == 0:
        return 0
    if pow(value, (p - 1) // 2, p) != 1:
        return None
    if p % 4 == 3:
        return pow(value, (p + 1) // 4, p)
    odd, twos = p - 1, 0
    while odd % 2 == 0:
        odd //= 2
        twos += 1
    nonresidue = 2
    while pow(nonresidue, (p - 1) // 2, p) != p - 1:
        nonresidue += 1
    m = twos
    c = pow(nonresidue, odd, p)
    t = pow(value, odd, p)
    root = pow(value, (odd + 1) // 2, p)
    while t != 1:
        index, probe = 1, t * t % p
        while probe != 1:
            probe = probe * probe % p
            index += 1
        factor = pow(c, 1 << (m - index - 1), p)
        root = root * factor % p
        t = t * factor * factor % p
        c = factor * factor % p
        m = index
    return root


def solve_quadratic(L, M, C, p, work):
    if L % p == 0:
        return None, "leading_zero"
    work["quadratic_sqrt_calls"] += 1
    root = sqrt_mod(M * M - 4 * L * C, p)
    if root is None:
        work["nonsplit_quadratics"] += 1
        return None, "nonsplit"
    if root == 0:
        work["repeated_quadratics"] += 1
        return None, "repeated"
    work["recovery_inversions"] += 1
    inverse = pow(2 * L % p, -1, p)
    roots = sorted({(-M + root) * inverse % p, (-M - root) * inverse % p})
    return (roots, "split") if len(roots) == 2 else (None, "repeated")


def qualifies(L, M, C, n, p):
    if L % p == 0 or pow(C, n, p) != pow(L, n, p):
        return False
    previous, current = 2 % p, -M % p
    for _ in range(2, n + 1):
        previous, current = current, ((-M) * current - C * L * previous) % p
    return (current if n else previous) == 2 * pow(L, n, p) % p


def evaluate_q(L, M, C, parameter, p):
    if parameter is None:
        return tuple((poly[2] if len(poly) > 2 else 0) % p for poly in (L, M, C))
    return tuple(evaluate_poly(poly, parameter, p) for poly in (L, M, C))


def evaluate_theta(basis, parameter, p):
    first, second = basis
    raw = second if parameter is None else [(first[index] + parameter * second[index]) % p for index in range(4)]
    return V11.projective(raw, p)


def recover(base, lookup, chosen, target, theta, qcoeff, p, a, control, work):
    roots, classification = solve_quadratic(*qcoeff, p, work)
    if roots is None:
        if classification == "leading_zero":
            work["filtered_leading_zero"] += 1
        return []
    work["residual_root_pairs"] += 1
    a1, a2, b0, b1 = theta
    r, s = target
    a0 = (s * b0 + r * s * b1 - r * a1 - r * r * a2) % p
    candidates = []
    for x in roots:
        aval = (a0 + a1 * x + a2 * x * x) % p
        bval = (b0 + b1 * x) % p
        possible = []
        if bval:
            work["recovery_inversions"] += 1
            y = -aval * pow(bval, -1, p) % p
            if control:
                y = -y % p
            possible.append(lookup.get((x, y)))
        elif aval == 0:
            possible.extend(index for point, index in lookup.items() if point[0] == x)
        work["base_hash_probes"] += 1
        candidates.append([index for index in possible if index is not None])
    found = []
    for left, right in itertools.product(*candidates):
        ids = tuple(sorted(chosen + (left, right)))
        if len(set(ids)) != 4 or len({base[index][0] for index in ids}) != 4:
            continue
        work["replay_trials"] += 1
        if G.point_sum(base, ids, p, a) == target:
            work["replay_hits"] += 1
            found.append(ids)
    return found


def reconstruct_pencils(base, target, p, a, b, n, rows, control=False, direct=False):
    lookup = {point: index for index, point in enumerate(base)}
    work, witnesses, audit = blank_work(), set(), None
    for i, j in itertools.combinations(range(len(base)), 2):
        if base[i][0] == base[j][0]:
            continue
        work["pair_pencils"] += 1
        basis = pair_kernel((rows[i], rows[j]), p)
        if basis is None:
            work["dependent_pairs"] += 1
            continue
        L, M, C, remainders = residual_binary_form(
            basis, target, p, a, b, (base[i][0], base[j][0]), work
        )
        for name, poly in (("l", L), ("m", M), ("k", C)):
            work[f"max_{name}_degree"] = max(work[f"max_{name}_degree"], len(poly) - 1)
            work[f"total_{name}_coefficients"] += len(poly)
        if any(not zero(remainder, p) for remainder in remainders):
            work["symbolic_division_failures"] += 1
            continue
        F = H = common = None
        if direct:
            parameters = list(range(p)) + [None]
        else:
            F, H, common, parameters = dickson_polynomials(L, M, C, n, p, work)
            for name, poly in (("f", F), ("g", H), ("gcd", common)):
                work[f"max_{name}_degree"] = max(work[f"max_{name}_degree"], len(poly) - 1)
                work[f"total_{name}_coefficients"] += len(poly)
            work["gcd_root_parameters"] += len(parameters)
            if qualifies(*evaluate_q(L, M, C, None, p), n, p):
                parameters.append(None)
                work["infinity_parameters"] += 1
        for parameter in parameters:
            work["tested_parameters"] += 1
            qcoeff = evaluate_q(L, M, C, parameter, p)
            if direct and not qualifies(*qcoeff, n, p):
                continue
            theta = evaluate_theta(basis, parameter, p)
            for witness in recover(base, lookup, (i, j), target, theta, qcoeff, p, a, control, work):
                witnesses.add(witness)
        certificate = {
            "chosen": [i, j],
            "basis": [list(vector) for vector in basis],
            "L": L,
            "M": M,
            "K": C,
            "remainders": remainders,
            "F": F,
            "G": H,
            "gcd": common,
            "parameters": ["infinity" if value is None else value for value in parameters],
        }
        if audit is None and not direct:
            audit = certificate
    work["duplicate_recoveries"] = work["replay_hits"] - len(witnesses)
    work["charged_field_operations"] = (
        work["symbolic_additions"]
        + work["symbolic_multiplications"]
        + work["symbolic_inversions"]
        + work["recovery_inversions"]
    )
    return sorted(witnesses), work, audit


def residual_operations(cost):
    return (
        cost["norm_multiplications"]
        + cost["norm_additions"]
        + cost["synthetic_multiplications"]
        + cost["synthetic_additions"]
        + cost["field_inversions"]
    )


def synthetic_controls():
    p, n = 11, 5
    work = blank_work()
    split_l, split_m, split_c = [1], [7], [3, 1]
    _, _, split_gcd, split_parameters = dickson_polynomials(split_l, split_m, split_c, n, p, work)
    split_roots, split_class = solve_quadratic(*evaluate_q(split_l, split_m, split_c, 0, p), p, work)
    split = split_parameters == [0] and split_gcd == [0, 1] and split_class == "split" and split_roots == [1, 3]
    nonsplit = solve_quadratic(1, 0, 1, p, work)[1] == "nonsplit"
    repeated = solve_quadratic(1, -2, 1, p, work)[1] == "repeated"
    leading = solve_quadratic(0, 1, 1, p, work)[1] == "leading_zero"
    infinity_l, infinity_m, infinity_c = [0, 0, 1], [0, 0, 7], [1, 0, 3]
    _, _, infinity_gcd, infinity_parameters = dickson_polynomials(
        infinity_l, infinity_m, infinity_c, n, p, work
    )
    infinity_q = evaluate_q(infinity_l, infinity_m, infinity_c, None, p)
    infinity = (
        infinity_parameters == []
        and infinity_gcd == [1]
        and qualifies(*infinity_q, n, p)
        and solve_quadratic(*infinity_q, p, work) == ([1, 3], "split")
        and all(
            not qualifies(*evaluate_q(infinity_l, infinity_m, infinity_c, parameter, p), n, p)
            for parameter in range(p)
        )
    )
    return {
        "split_pencil_exact_root": split,
        "nonsplit_rejected": nonsplit,
        "repeated_rejected": repeated,
        "leading_zero_rejected": leading,
        "infinity_only_pencil": infinity,
    }


def verify_cell(cell, fixture):
    panel, p, a, b, n, arm = fixture
    require((cell["panel"], cell["p"], cell["a"], cell["b"], cell["n"], cell["arm"]) == fixture, "cell identity")
    base, valid_x = G.factor_base(p, a, b, n)
    target, planted, target_seed = G.derive_target(p, a, b, n, arm, base)
    require(cell["target"] == list(target) and cell["target_seed"] == target_seed, "target")
    require(cell["planted_ids"] == planted, "planted")
    require(cell["base_points"] == len(base) and cell["base_x"] == len(valid_x), "base census")
    truth = V11.direct_witnesses(base, target, p, a)
    require(cell["ground_witness_count"] == len(truth), "ground count")
    require(cell["ground_witness_hash"] == G.solution_hash(truth), "ground hash")
    require(cell["pair_sum"] == Q13.pair_stats(base, target, p, a), "pair control")

    rows = [Q13.canonical_row(point, target, p) for point in base]
    wrong_rows = [Q13.canonical_row(point, target, p, True) for point in base]
    require(cell["candidate_rows"] == [list(row) for row in rows], "candidate rows")
    require(cell["control_rows"] == [list(row) for row in wrong_rows], "control rows")

    candidate, candidate_cost, audit = reconstruct_pencils(base, target, p, a, b, n, rows)
    require(cell["candidate_witness_count"] == len(candidate), "candidate count")
    require(cell["candidate_witness_hash"] == G.solution_hash(candidate), "candidate hash")
    require(cell["candidate_exact_match"] == (candidate == truth), "candidate exact")
    require(cell["candidate_planted_replayed"] == (arm != "planted" or tuple(planted) in set(candidate)), "candidate planted")
    require(cell["candidate_cost"] == candidate_cost, "candidate cost")
    require(cell["candidate_audit"] == audit, "candidate audit")

    direct, direct_cost, _ = reconstruct_pencils(base, target, p, a, b, n, rows, direct=True)
    require(cell["direct_pencil_witness_count"] == len(direct), "direct count")
    require(cell["direct_pencil_witness_hash"] == G.solution_hash(direct), "direct hash")
    require(cell["direct_pencil_exact_match"] == (direct == truth), "direct exact")
    require(cell["direct_pencil_cost"] == direct_cost, "direct cost")

    wrong, wrong_cost, _ = reconstruct_pencils(base, target, p, a, b, n, wrong_rows, control=True)
    require(cell["orientation_control_witness_count"] == len(wrong), "wrong count")
    require(cell["orientation_control_witness_hash"] == G.solution_hash(wrong), "wrong hash")
    require(cell["orientation_control_cost"] == wrong_cost, "wrong cost")

    residual, residual_cost, _ = Q13.reconstruct_residual(base, target, p, a, b, rows, False)
    require(cell["residual_witness_count"] == len(residual), "residual count")
    require(cell["residual_witness_hash"] == G.solution_hash(residual), "residual hash")
    require(cell["residual_exact_match"] == (residual == truth), "residual exact")
    require(cell["residual_cost"] == residual_cost, "residual cost")
    require(cell["residual_charged_field_operations"] == residual_operations(residual_cost), "residual operations")


def expected_decision(cells, controls):
    valid = all(
        cell["candidate_exact_match"]
        and cell["candidate_planted_replayed"]
        and cell["direct_pencil_exact_match"]
        and cell["residual_exact_match"]
        and cell["candidate_cost"]["symbolic_division_failures"] == 0
        for cell in cells
    ) and all(controls.values())
    if not valid:
        return "INVALID_EXPERIMENT", {}
    oos = [cell for cell in cells if cell["panel"] == "oos"]
    compressed = len(oos) == 10 and all(
        cell["candidate_cost"]["gcd_root_parameters"] + cell["candidate_cost"]["infinity_parameters"]
        < cell["direct_pencil_cost"]["tested_parameters"]
        and cell["candidate_cost"]["gcd_root_parameters"] + cell["candidate_cost"]["infinity_parameters"]
        < cell["residual_cost"]["rank_three_triples"]
        for cell in oos
    )
    operation_advance = compressed and all(
        cell["candidate_cost"]["charged_field_operations"] < cell["residual_charged_field_operations"]
        for cell in oos
    )
    decision = (
        "PAIR_PENCIL_COMPONENT_ADVANCE"
        if operation_advance
        else "PAIR_PENCIL_ROOT_COMPRESSION_BUT_OPERATION_DOMINATED"
        if compressed
        else "PAIR_PENCIL_NO_COMPONENT_ADVANCE"
    )
    summary = {
        "cells": len(cells),
        "oos_cells": len(oos),
        "witnesses": sum(cell["ground_witness_count"] for cell in cells),
        "candidate_recovered_witnesses": sum(cell["candidate_witness_count"] for cell in cells),
        "direct_pencil_recovered_witnesses": sum(cell["direct_pencil_witness_count"] for cell in cells),
        "residual_recovered_witnesses": sum(cell["residual_witness_count"] for cell in cells),
        "orientation_control_recovered_witnesses": sum(cell["orientation_control_witness_count"] for cell in cells),
        "pair_pencils": sum(cell["candidate_cost"]["pair_pencils"] for cell in cells),
        "gcd_root_parameters": sum(cell["candidate_cost"]["gcd_root_parameters"] for cell in cells),
        "infinity_parameters": sum(cell["candidate_cost"]["infinity_parameters"] for cell in cells),
        "direct_pencil_parameter_visits": sum(cell["direct_pencil_cost"]["tested_parameters"] for cell in cells),
        "residual_rank_three_triples": sum(cell["residual_cost"]["rank_three_triples"] for cell in cells),
        "candidate_charged_field_operations": sum(cell["candidate_cost"]["charged_field_operations"] for cell in cells),
        "residual_charged_field_operations": sum(cell["residual_charged_field_operations"] for cell in cells),
        "generic_pair_additions": sum(cell["pair_sum"]["pair_additions"] for cell in cells),
        "oos_root_compressed_cells": sum(
            cell["candidate_cost"]["gcd_root_parameters"] + cell["candidate_cost"]["infinity_parameters"]
            < cell["direct_pencil_cost"]["tested_parameters"]
            and cell["candidate_cost"]["gcd_root_parameters"] + cell["candidate_cost"]["infinity_parameters"]
            < cell["residual_cost"]["rank_three_triples"]
            for cell in oos
        ),
        "oos_operation_advance_cells": sum(
            cell["candidate_cost"]["charged_field_operations"] < cell["residual_charged_field_operations"]
            for cell in oos
        ),
        "planted_candidate_replays": sum(
            cell["candidate_planted_replayed"] for cell in cells if cell["arm"] == "planted"
        ),
    }
    return decision, summary


def fixture_sequence():
    return [
        (panel, p, a, b, n, arm)
        for panel, p, a, b, sizes in FIXTURES
        for n in sizes
        for arm in ("fresh", "planted")
    ]


def verify_document(document):
    require(document["schema"] == SCHEMA, "schema")
    require(document["protocol_id"] == PROTOCOL, "protocol")
    require(document["master_label"] == MASTER_LABEL and document["master_seed_hex"] == MASTER_HEX, "master custody")
    controls = synthetic_controls()
    require(document["synthetic_controls"] == controls and all(controls.values()), "synthetic controls")
    fixtures = fixture_sequence()
    require(len(document["cells"]) == len(fixtures) == 22, "cell count")
    for cell, fixture in zip(document["cells"], fixtures):
        verify_cell(cell, fixture)
    decision, summary = expected_decision(document["cells"], controls)
    require(document["decision"] == decision, "decision")
    require(document["summary"] == summary, "summary")
    return decision, summary


def mutations(document):
    def altered(name, action):
        candidate = copy.deepcopy(document)
        action(candidate)
        return name, candidate

    audit_cell = next(
        index for index, cell in enumerate(document["cells"])
        if cell["candidate_audit"] and cell["candidate_audit"]["parameters"]
    )
    planted_cell = next(index for index, cell in enumerate(document["cells"]) if cell["arm"] == "planted")
    return [
        altered("target", lambda d: d["cells"][0]["target"].__setitem__(0, d["cells"][0]["target"][0] + 1)),
        altered("kernel_basis", lambda d: d["cells"][0]["candidate_audit"]["basis"][0].__setitem__(0, d["cells"][0]["candidate_audit"]["basis"][0][0] + 1)),
        altered("L_coefficient", lambda d: d["cells"][0]["candidate_audit"]["L"].__setitem__(0, d["cells"][0]["candidate_audit"]["L"][0] + 1)),
        altered("F_coefficient", lambda d: d["cells"][0]["candidate_audit"]["F"].__setitem__(0, d["cells"][0]["candidate_audit"]["F"][0] + 1)),
        altered("G_coefficient", lambda d: d["cells"][0]["candidate_audit"]["G"].__setitem__(0, d["cells"][0]["candidate_audit"]["G"][0] + 1)),
        altered("gcd_coefficient", lambda d: d["cells"][0]["candidate_audit"]["gcd"].__setitem__(0, d["cells"][0]["candidate_audit"]["gcd"][0] + 1)),
        altered("parameter", lambda d: d["cells"][audit_cell]["candidate_audit"]["parameters"].__setitem__(0, "infinity" if d["cells"][audit_cell]["candidate_audit"]["parameters"][0] != "infinity" else 0)),
        altered("witness_hash", lambda d: d["cells"][planted_cell].__setitem__("candidate_witness_hash", "00" * 32)),
        altered("infinity_control", lambda d: d["synthetic_controls"].__setitem__("infinity_only_pencil", False)),
        altered("operation_count", lambda d: d["cells"][0]["candidate_cost"].__setitem__("symbolic_multiplications", d["cells"][0]["candidate_cost"]["symbolic_multiplications"] + 1)),
        altered("decision", lambda d: d.__setitem__("decision", "PAIR_PENCIL_COMPONENT_ADVANCE" if d["decision"] != "PAIR_PENCIL_COMPONENT_ADVANCE" else "PAIR_PENCIL_NO_COMPONENT_ADVANCE")),
    ]


def verify_with_mutations(path):
    raw = Path(path).read_bytes()
    document = json.loads(raw)
    decision, summary = verify_document(document)
    receipts = []
    for name, mutated in mutations(document):
        try:
            verify_document(mutated)
        except (Reject, KeyError, TypeError, ValueError, ZeroDivisionError) as error:
            receipts.append({"name": name, "rejected": True, "reason": str(error)})
        else:
            raise Reject(f"mutation accepted: {name}")
    return {
        "schema": "primefield-ic-independent-verification/v1",
        "protocol_id": PROTOCOL,
        "result_sha256": hashlib.sha256(raw).hexdigest(),
        "decision": decision,
        "cells_reconstructed": summary["cells"],
        "witnesses_reconstructed": summary["witnesses"],
        "pair_pencils_reconstructed": summary["pair_pencils"],
        "mutations": receipts,
        "all_mutations_rejected": all(item["rejected"] for item in receipts),
        "verifier_boundary": "direct four-subset truth; independent pair-kernel, binary norm, Dickson-gcd, rational-root, pencil, residual, control, cost, and decision reconstruction; no Protocol-014 producer import",
    }


def selftest():
    work = blank_work()
    polynomial = multiply_poly([1, 1], [2, 1], 11, work)
    assert rational_roots(polynomial, 11, work) == [9, 10]
    assert all(synthetic_controls().values())
    assert pair_kernel(((1, 0, 0, 0), (0, 1, 0, 0)), 7) == [(0, 0, 1, 0), (0, 0, 0, 1)]
    print("pair-pencil Dickson independent verifier selftest: pass")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--selftest", action="store_true")
    parser.add_argument("--mutations")
    args = parser.parse_args()
    try:
        if args.selftest:
            selftest()
        elif args.mutations:
            print(json.dumps(verify_with_mutations(args.mutations), sort_keys=True, separators=(",", ":")))
        else:
            parser.error("use --selftest or --mutations RESULT")
    except Reject as error:
        print(f"verification rejected: {error}", file=sys.stderr)
        raise SystemExit(1)


if __name__ == "__main__":
    main()
