#!/usr/bin/env python3
"""Producer for frozen Protocol 014 pair-pencil Dickson-gcd locator."""

import argparse
import importlib.util
import itertools
import json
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


def load_protocol013():
    path = Path(__file__).parents[1] / "primefield_ic_elliptic_normal_residual_quintic_20261130" / "residual_quintic.py"
    spec = importlib.util.spec_from_file_location("protocol013_residual", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


R = load_protocol013()
Q = R.Q
P = R.P
GEO = R.G


def new_work():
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


def trim(poly, p):
    out = [value % p for value in poly]
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return out


def is_zero(poly, p):
    return trim(poly, p) == [0]


def poly_add(left, right, p, work, subtract=False):
    out = []
    for i in range(max(len(left), len(right))):
        x = left[i] if i < len(left) else 0
        y = right[i] if i < len(right) else 0
        out.append((x - y if subtract else x + y) % p)
        work["symbolic_additions"] += 1
    return trim(out, p)


def poly_neg(poly, p):
    return trim([(-value) % p for value in poly], p)


def poly_scale(poly, scalar, p, work):
    out = []
    for value in poly:
        out.append(value * scalar % p)
        work["symbolic_multiplications"] += 1
    return trim(out, p)


def poly_mul(left, right, p, work):
    out = [0] * (len(left) + len(right) - 1)
    for i, x in enumerate(left):
        for j, y in enumerate(right):
            out[i + j] = (out[i + j] + x * y) % p
            work["symbolic_multiplications"] += 1
            work["symbolic_additions"] += 1
    return trim(out, p)


def poly_divmod(numerator, denominator, p, work):
    numerator = trim(numerator, p)
    denominator = trim(denominator, p)
    if is_zero(denominator, p):
        raise ZeroDivisionError("zero polynomial divisor")
    work["polynomial_divisions"] += 1
    if len(numerator) < len(denominator):
        return [0], numerator
    inverse = pow(denominator[-1], -1, p)
    work["symbolic_inversions"] += 1
    quotient = [0] * (len(numerator) - len(denominator) + 1)
    remainder = list(numerator)
    while len(remainder) >= len(denominator) and not is_zero(remainder, p):
        shift = len(remainder) - len(denominator)
        coefficient = remainder[-1] * inverse % p
        work["symbolic_multiplications"] += 1
        quotient[shift] = coefficient
        for j, value in enumerate(denominator):
            remainder[shift + j] = (remainder[shift + j] - coefficient * value) % p
            work["symbolic_multiplications"] += 1
            work["symbolic_additions"] += 1
        remainder = trim(remainder, p)
    return trim(quotient, p), trim(remainder, p)


def poly_mod(poly, modulus, p, work):
    return poly_divmod(poly, modulus, p, work)[1]


def poly_monic(poly, p, work):
    poly = trim(poly, p)
    if is_zero(poly, p):
        return [0]
    inverse = pow(poly[-1], -1, p)
    work["symbolic_inversions"] += 1
    return poly_scale(poly, inverse, p, work)


def poly_gcd(left, right, p, work):
    left, right = trim(left, p), trim(right, p)
    while not is_zero(right, p):
        _, remainder = poly_divmod(left, right, p, work)
        work["gcd_steps"] += 1
        left, right = right, remainder
    return poly_monic(left, p, work)


def poly_pow(base, exponent, p, work, modulus=None):
    result = [1]
    value = trim(base, p)
    while exponent:
        if exponent & 1:
            result = poly_mul(result, value, p, work)
            if modulus is not None:
                result = poly_mod(result, modulus, p, work)
        exponent >>= 1
        if exponent:
            value = poly_mul(value, value, p, work)
            if modulus is not None:
                value = poly_mod(value, modulus, p, work)
    return trim(result, p)


def poly_eval(poly, value, p):
    result = 0
    for coefficient in reversed(poly):
        result = (result * value + coefficient) % p
    return result


def split_linear_factors(poly, p, work):
    poly = poly_monic(poly, p, work)
    if len(poly) <= 1:
        return []
    x_to_p = poly_pow([0, 1], p, p, work, poly)
    linear_part = poly_gcd(poly, poly_add(x_to_p, [0, 1], p, work, subtract=True), p, work)

    def recurse(factor):
        degree = len(factor) - 1
        if degree == 0:
            return []
        if degree == 1:
            root = -factor[0] * pow(factor[1], -1, p) % p
            work["symbolic_inversions"] += 1
            return [root]
        for constant in range(p):
            work["factor_split_attempts"] += 1
            splitter = poly_pow([constant, 1], (p - 1) // 2, p, work, factor)
            splitter = poly_add(splitter, [1], p, work, subtract=True)
            left = poly_gcd(factor, splitter, p, work)
            if 0 < len(left) - 1 < degree:
                right, remainder = poly_divmod(factor, left, p, work)
                if not is_zero(remainder, p):
                    raise ValueError("factor split remainder")
                return recurse(poly_monic(left, p, work)) + recurse(poly_monic(right, p, work))
        raise ValueError("deterministic linear-factor split failed")

    roots = sorted(set(recurse(linear_part)))
    if any(poly_eval(poly, root, p) for root in roots):
        raise ValueError("reported non-root")
    return roots


def xpoly_add(left, right, p, work, subtract=False):
    out = []
    zero = [0]
    for i in range(max(len(left), len(right))):
        out.append(poly_add(left[i] if i < len(left) else zero, right[i] if i < len(right) else zero, p, work, subtract))
    while len(out) > 1 and is_zero(out[-1], p):
        out.pop()
    return out


def xpoly_mul(left, right, p, work):
    out = [[0] for _ in range(len(left) + len(right) - 1)]
    for i, x in enumerate(left):
        for j, y in enumerate(right):
            out[i + j] = poly_add(out[i + j], poly_mul(x, y, p, work), p, work)
    while len(out) > 1 and is_zero(out[-1], p):
        out.pop()
    return out


def xpoly_synthetic(poly, root, p, work):
    if len(poly) <= 1:
        return [[0]], poly[0]
    degree = len(poly) - 1
    carried = [[0] for _ in range(degree + 1)]
    carried[degree] = poly[degree]
    for index in range(degree - 1, -1, -1):
        carried[index] = poly_add(poly[index], poly_scale(carried[index + 1], root, p, work), p, work)
    return carried[1:], carried[0]


def pencil_basis(rows, p):
    reduced, pivots = P.rref(rows, p)
    if len(pivots) != 2:
        return None
    return P.kernel_basis(reduced, p)


def symbolic_residual(basis, target, p, a, b, selected_x, work):
    left, right = basis
    theta = [[left[i], right[i]] for i in range(4)]
    a1, a2, b0, b1 = theta
    r, s = target
    a0 = poly_add(poly_add(poly_scale(b0, s, p, work), poly_scale(b1, r * s % p, p, work), p, work), poly_add(poly_scale(a1, r, p, work), poly_scale(a2, r * r % p, p, work), p, work), p, work, subtract=True)
    avec = [a0, a1, a2]
    bvec = [b0, b1]
    norm = xpoly_add(xpoly_mul(avec, avec, p, work), xpoly_mul([ [b], [a], [0], [1] ], xpoly_mul(bvec, bvec, p, work), p, work), p, work, subtract=True)
    quotient = norm
    remainders = []
    for root in [r] + list(selected_x):
        quotient, remainder = xpoly_synthetic(quotient, root, p, work)
        remainders.append(trim(remainder, p))
    while len(quotient) < 3:
        quotient.append([0])
    if len(quotient) > 3:
        raise ValueError("residual degree above two")
    return trim(quotient[2], p), trim(quotient[1], p), trim(quotient[0], p), remainders


def dickson_equations(L, M, K, n, p, work):
    lpow = poly_pow(L, n, p, work)
    kpow = poly_pow(K, n, p, work)
    fpoly = poly_add(kpow, lpow, p, work, subtract=True)
    r0 = [2]
    r1 = poly_neg(M, p)
    kl = poly_mul(K, L, p, work)
    for _ in range(2, n + 1):
        first = poly_mul(poly_neg(M, p), r1, p, work)
        second = poly_mul(kl, r0, p, work)
        r0, r1 = r1, poly_add(first, second, p, work, subtract=True)
    rn = r1 if n else r0
    gpoly = poly_add(rn, poly_scale(lpow, 2, p, work), p, work, subtract=True)
    gcd = poly_gcd(fpoly, gpoly, p, work)
    roots = split_linear_factors(gcd, p, work)
    return fpoly, gpoly, gcd, roots


def tonelli_shanks(value, p):
    value %= p
    if value == 0:
        return 0
    if pow(value, (p - 1) // 2, p) != 1:
        return None
    if p % 4 == 3:
        return pow(value, (p + 1) // 4, p)
    q, s = p - 1, 0
    while q % 2 == 0:
        s += 1
        q //= 2
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1
    m, c, t, root = s, pow(z, q, p), pow(value, q, p), pow(value, (q + 1) // 2, p)
    while t != 1:
        i, probe = 1, t * t % p
        while probe != 1:
            probe = probe * probe % p
            i += 1
        power = pow(c, 1 << (m - i - 1), p)
        root = root * power % p
        t = t * power * power % p
        c = power * power % p
        m = i
    return root


def quadratic_roots(L, M, K, p, work):
    if L % p == 0:
        return None, "leading_zero"
    discriminant = (M * M - 4 * L * K) % p
    work["quadratic_sqrt_calls"] += 1
    square_root = tonelli_shanks(discriminant, p)
    if square_root is None:
        work["nonsplit_quadratics"] += 1
        return None, "nonsplit"
    if square_root == 0:
        work["repeated_quadratics"] += 1
        return None, "repeated"
    inverse = pow(2 * L % p, -1, p)
    work["recovery_inversions"] += 1
    roots = sorted({(-M + square_root) * inverse % p, (-M - square_root) * inverse % p})
    if len(roots) != 2:
        return None, "repeated"
    return roots, "split"


def theta_at(basis, parameter, p):
    left, right = basis
    if parameter is None:
        return P.canonical(right, p)
    return P.canonical([(left[i] + parameter * right[i]) % p for i in range(4)], p)


def q_at(L, M, K, parameter, p):
    if parameter is None:
        return tuple((poly[2] if len(poly) > 2 else 0) % p for poly in (L, M, K))
    return tuple(poly_eval(poly, parameter, p) for poly in (L, M, K))


def scalar_dickson_qualifies(L, M, K, n, p):
    if L % p == 0:
        return False
    if pow(K, n, p) != pow(L, n, p):
        return False
    r0, r1 = 2 % p, (-M) % p
    for _ in range(2, n + 1):
        r0, r1 = r1, ((-M) * r1 - K * L * r0) % p
    rn = r1 if n else r0
    return rn == 2 * pow(L, n, p) % p


def recover_pair(base, by_point, chosen, target, theta, qcoeff, p, a, orientation, work):
    roots, classification = quadratic_roots(*qcoeff, p, work)
    if roots is None:
        if classification == "leading_zero":
            work["filtered_leading_zero"] += 1
        return []
    work["residual_root_pairs"] += 1
    a1, a2, b0, b1 = theta
    r, s = target
    a0 = (s * b0 + r * s * b1 - r * a1 - r * r * a2) % p
    candidate_ids = []
    for x in roots:
        aval = (a0 + a1 * x + a2 * x * x) % p
        bval = (b0 + b1 * x) % p
        possible = []
        if bval:
            y = -aval * pow(bval, -1, p) % p
            work["recovery_inversions"] += 1
            if orientation == "control":
                y = -y % p
            possible.append(by_point.get((x, y)))
        elif aval == 0:
            possible.extend(index for point, index in by_point.items() if point[0] == x)
        possible = [index for index in possible if index is not None]
        work["base_hash_probes"] += 1
        candidate_ids.append(possible)
    found = []
    for left_id, right_id in itertools.product(*candidate_ids):
        ids = tuple(sorted(chosen + (left_id, right_id)))
        if len(set(ids)) != 4 or len({base[index][0] for index in ids}) != 4:
            continue
        work["replay_trials"] += 1
        if GEO.point_sum(base, ids, p, a) == target:
            work["replay_hits"] += 1
            found.append(ids)
    return found


def pencil_locator(base, target, p, a, b, n, rows, orientation, direct=False):
    by_point = {point: index for index, point in enumerate(base)}
    work = new_work()
    found = set()
    audit = None
    for i, j in itertools.combinations(range(len(base)), 2):
        if base[i][0] == base[j][0]:
            continue
        work["pair_pencils"] += 1
        basis = pencil_basis((rows[i], rows[j]), p)
        if basis is None:
            work["dependent_pairs"] += 1
            continue
        L, M, K, remainders = symbolic_residual(basis, target, p, a, b, (base[i][0], base[j][0]), work)
        work["max_l_degree"] = max(work["max_l_degree"], len(L) - 1)
        work["max_m_degree"] = max(work["max_m_degree"], len(M) - 1)
        work["max_k_degree"] = max(work["max_k_degree"], len(K) - 1)
        work["total_l_coefficients"] += len(L)
        work["total_m_coefficients"] += len(M)
        work["total_k_coefficients"] += len(K)
        if any(not is_zero(remainder, p) for remainder in remainders):
            work["symbolic_division_failures"] += 1
            continue
        parameters = []
        fpoly = gpoly = gcd = None
        if direct:
            parameters = list(range(p)) + [None]
        else:
            fpoly, gpoly, gcd, parameters = dickson_equations(L, M, K, n, p, work)
            work["max_f_degree"] = max(work["max_f_degree"], len(fpoly) - 1)
            work["max_g_degree"] = max(work["max_g_degree"], len(gpoly) - 1)
            work["max_gcd_degree"] = max(work["max_gcd_degree"], len(gcd) - 1)
            work["total_f_coefficients"] += len(fpoly)
            work["total_g_coefficients"] += len(gpoly)
            work["total_gcd_coefficients"] += len(gcd)
            work["gcd_root_parameters"] += len(parameters)
            infinity_q = q_at(L, M, K, None, p)
            if scalar_dickson_qualifies(*infinity_q, n, p):
                parameters.append(None)
                work["infinity_parameters"] += 1
        for parameter in parameters:
            work["tested_parameters"] += 1
            qcoeff = q_at(L, M, K, parameter, p)
            if direct and not scalar_dickson_qualifies(*qcoeff, n, p):
                continue
            theta = theta_at(basis, parameter, p)
            for witness in recover_pair(base, by_point, (i, j), target, theta, qcoeff, p, a, orientation, work):
                found.add(witness)
        certificate = {
            "chosen": [i, j],
            "basis": [list(vector) for vector in basis],
            "L": L,
            "M": M,
            "K": K,
            "remainders": remainders,
            "F": fpoly,
            "G": gpoly,
            "gcd": gcd,
            "parameters": ["infinity" if value is None else value for value in parameters],
        }
        if audit is None and not direct:
            audit = certificate
    work["duplicate_recoveries"] = work["replay_hits"] - len(found)
    work["charged_field_operations"] = (
        work["symbolic_additions"]
        + work["symbolic_multiplications"]
        + work["symbolic_inversions"]
        + work["recovery_inversions"]
    )
    return sorted(found), work, audit


def residual_charged_operations(cost):
    return (
        cost["norm_multiplications"]
        + cost["norm_additions"]
        + cost["synthetic_multiplications"]
        + cost["synthetic_additions"]
        + cost["field_inversions"]
    )


def synthetic_controls():
    p, n = 11, 5
    work = new_work()
    split_l, split_m, split_k = [1], [7], [3, 1]
    _, _, split_gcd, split_parameters = dickson_equations(split_l, split_m, split_k, n, p, work)
    split_roots, split_class = quadratic_roots(*q_at(split_l, split_m, split_k, 0, p), p, work)
    split = split_parameters == [0] and split_gcd == [0, 1] and split_class == "split" and split_roots == [1, 3]
    nonsplit = quadratic_roots(1, 0, 1, p, work)[1] == "nonsplit"
    repeated = quadratic_roots(1, -2, 1, p, work)[1] == "repeated"
    leading_zero = quadratic_roots(0, 1, 1, p, work)[1] == "leading_zero"
    infinity_l, infinity_m, infinity_k = [0, 0, 1], [0, 0, 7], [1, 0, 3]
    _, _, infinity_gcd, infinity_parameters = dickson_equations(infinity_l, infinity_m, infinity_k, n, p, work)
    infinity_q = q_at(infinity_l, infinity_m, infinity_k, None, p)
    infinity_only = (
        infinity_parameters == []
        and infinity_gcd == [1]
        and scalar_dickson_qualifies(*infinity_q, n, p)
        and quadratic_roots(*infinity_q, p, work) == ([1, 3], "split")
        and all(
            not scalar_dickson_qualifies(*q_at(infinity_l, infinity_m, infinity_k, parameter, p), n, p)
            for parameter in range(p)
        )
    )
    return {
        "split_pencil_exact_root": split,
        "nonsplit_rejected": nonsplit,
        "repeated_rejected": repeated,
        "leading_zero_rejected": leading_zero,
        "infinity_only_pencil": infinity_only,
    }


def solve_cell(panel, p, a, b, n, arm):
    base, valid_x = GEO.factor_base(p, a, b, n)
    target, planted, target_seed = GEO.derive_target(p, a, b, n, arm, base)
    corrected_rows = [Q.corrected_row(point, target, p) for point in base]
    control_rows = [Q.wrong_orientation_row(point, target, p) for point in base]
    ground, pair_cost = P.pair_sum_control(base, target, p, a)
    candidate, candidate_cost, audit = pencil_locator(base, target, p, a, b, n, corrected_rows, "corrected")
    direct, direct_cost, _ = pencil_locator(base, target, p, a, b, n, corrected_rows, "corrected", True)
    wrong, wrong_cost, _ = pencil_locator(base, target, p, a, b, n, control_rows, "control")
    residual, residual_cost, _ = R.complete_by_residual(base, target, p, a, b, corrected_rows, "corrected")
    return {
        "panel": panel,
        "p": p,
        "a": a,
        "b": b,
        "n": n,
        "arm": arm,
        "target": list(target),
        "target_seed": target_seed,
        "planted_ids": planted,
        "base_points": len(base),
        "base_x": len(valid_x),
        "candidate_rows": [list(row) for row in corrected_rows],
        "control_rows": [list(row) for row in control_rows],
        "ground_witness_count": len(ground),
        "ground_witness_hash": GEO.solution_hash(ground),
        "candidate_witness_count": len(candidate),
        "candidate_witness_hash": GEO.solution_hash(candidate),
        "candidate_exact_match": candidate == ground,
        "candidate_planted_replayed": arm != "planted" or tuple(planted) in set(candidate),
        "candidate_cost": candidate_cost,
        "candidate_audit": audit,
        "direct_pencil_witness_count": len(direct),
        "direct_pencil_witness_hash": GEO.solution_hash(direct),
        "direct_pencil_exact_match": direct == ground,
        "direct_pencil_cost": direct_cost,
        "orientation_control_witness_count": len(wrong),
        "orientation_control_witness_hash": GEO.solution_hash(wrong),
        "orientation_control_cost": wrong_cost,
        "residual_witness_count": len(residual),
        "residual_witness_hash": GEO.solution_hash(residual),
        "residual_exact_match": residual == ground,
        "residual_cost": residual_cost,
        "residual_charged_field_operations": residual_charged_operations(residual_cost),
        "pair_sum": pair_cost,
    }


def decide(cells, controls):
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
    return decision, {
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
        "oos_operation_advance_cells": sum(cell["candidate_cost"]["charged_field_operations"] < cell["residual_charged_field_operations"] for cell in oos),
        "planted_candidate_replays": sum(cell["candidate_planted_replayed"] for cell in cells if cell["arm"] == "planted"),
    }


def produce():
    controls = synthetic_controls()
    cells = []
    for panel, p, a, b, sizes in FIXTURES:
        for n in sizes:
            for arm in ("fresh", "planted"):
                cells.append(solve_cell(panel, p, a, b, n, arm))
    decision, summary = decide(cells, controls)
    return {
        "schema": SCHEMA,
        "protocol_id": PROTOCOL,
        "master_label": MASTER_LABEL,
        "master_seed_hex": MASTER_HEX,
        "synthetic_controls": controls,
        "cells": cells,
        "summary": summary,
        "decision": decision,
    }


def selftest():
    work = new_work()
    f = poly_mul([1, 1], [2, 1], 11, work)
    assert sorted(split_linear_factors(f, 11, work)) == [9, 10]
    assert all(synthetic_controls().values())
    rows = [(1, 0, 0, 0), (0, 1, 0, 0)]
    basis = pencil_basis(rows, 7)
    assert basis is not None and len(basis) == 2
    print("pair-pencil Dickson producer selftest: pass")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--selftest", action="store_true")
    args = parser.parse_args()
    if args.selftest:
        selftest()
    else:
        print(json.dumps(produce(), sort_keys=True, separators=(",", ":")))


if __name__ == "__main__":
    main()
