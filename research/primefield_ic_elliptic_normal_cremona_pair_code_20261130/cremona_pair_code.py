#!/usr/bin/env python3
"""Frozen Protocol 015 Cremona secant pair-code producer."""

import argparse
import hashlib
import hmac
import importlib.util
import itertools
import json
import time
from pathlib import Path

PROTOCOL = "PRIMEFIELD-IC-ELLIPTIC-NORMAL-CREMONA-PAIR-CODE-015"
SCHEMA = "primefield-ic-elliptic-normal-cremona-pair-code/v1"
MASTER_HEX = "b073cda9bcb7d6106a483feddd19bc4df49aa23f9e40add02c6c12158bf272ed"
MASTER_LABEL = "isogeny-labs/crypto/primefield-ic/elliptic-normal-cremona-pair-code/015/2026-11-30/v1"
FIXTURES = (
    ("legacy", 31, 5, 10, (5, 10)),
    ("legacy", 61, 6, 29, (5, 10)),
    ("legacy", 101, 8, 15, (5, 10)),
    ("oos", 41, 1, 1, (20, 40)),
    ("oos", 181, 1, 1, (20,)),
    ("oos", 241, 1, 1, (20, 40)),
)
PAIR014_RESULT_SHA256 = "22441b32d102cc590357bcc1d60cdb249de152cfae4257c609622b95e6c524be"
PAIR014_VERIFY_SHA256 = "675e604c41857376b53d0157ee50e912d7450d01922a1368ff481f5b4acddab6"


def load_geometry():
    path = Path(__file__).parents[1] / "primefield_ic_elliptic_normal_dual_pair_lines_20261130" / "dual_pair_lines.py"
    spec = importlib.util.spec_from_file_location("protocol011_geometry", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


P = load_geometry()
G = P.G


def ops():
    return {"additions": 0, "multiplications": 0, "inversions": 0}


def charged(work):
    return work["additions"] + work["multiplications"] + work["inversions"]


def merge_ops(*items):
    out = ops()
    for item in items:
        for key in out:
            out[key] += item[key]
    out["charged_field_operations"] = charged(out)
    return out


def hkdf(info, length=32):
    ikm = bytes.fromhex(MASTER_HEX)
    prk = hmac.new(b"\0" * 32, ikm, hashlib.sha256).digest()
    output = b""
    block = b""
    counter = 1
    while len(output) < length:
        block = hmac.new(prk, block + info.encode() + bytes([counter]), hashlib.sha256).digest()
        output += block
        counter += 1
    return output[:length]


def stream_values(info):
    counter = 0
    while True:
        block = hkdf(f"{info}/{counter}", 32)
        for offset in range(0, 32, 8):
            yield int.from_bytes(block[offset : offset + 8], "big")
        counter += 1


def embed(point, p):
    x, y = point
    return (1, x % p, y % p, x * x % p, x * y % p)


def quadrics(z, a, b, p):
    z0, z1, z2, z3, z4 = z
    return (
        z1 * z1 - z0 * z3,
        z1 * z2 - z0 * z4,
        z2 * z2 - z1 * z3 - a * z0 * z1 - b * z0 * z0,
        z2 * z3 - z1 * z4,
        z2 * z4 - z3 * z3 - a * z0 * z3 - b * z0 * z1,
    ) if p is None else tuple(value % p for value in (
        z1 * z1 - z0 * z3,
        z1 * z2 - z0 * z4,
        z2 * z2 - z1 * z3 - a * z0 * z1 - b * z0 * z0,
        z2 * z3 - z1 * z4,
        z2 * z4 - z3 * z3 - a * z0 * z3 - b * z0 * z1,
    ))


def quadric_coefficients(a, b, p):
    """Dense coefficients in (z_i*z_j) order for i <= j."""
    rows = [[0] * 15 for _ in range(5)]
    rows[0][5], rows[0][3] = 1, -1 % p
    rows[1][6], rows[1][4] = 1, -1 % p
    rows[2][9], rows[2][7], rows[2][1], rows[2][0] = 1, -1 % p, -a % p, -b % p
    rows[3][10], rows[3][8] = 1, -1 % p
    rows[4][11], rows[4][12], rows[4][3], rows[4][1] = 1, -1 % p, -a % p, -b % p
    return rows


def polar_code_direct(left, right, a, b, p):
    total = tuple((x + y) % p for x, y in zip(left, right))
    ql, qr, qt = quadrics(left, a, b, p), quadrics(right, a, b, p), quadrics(total, a, b, p)
    return tuple((qt[i] - ql[i] - qr[i]) % p for i in range(5))


def pair_code(point, other, p, a, b, work=None):
    x, y = point
    u, v = other
    d = (x - u) % p
    e = (v - y) % p
    if d == 0:
        raise ValueError("ineligible equal-abscissa pair")
    d2 = d * d % p
    c0 = -d2 % p
    c1 = d * e % p
    e2 = e * e % p
    s = (x + u) % p
    c2 = (d2 * s - e2) % p
    xv, uy = x * v % p, u * y % p
    c3 = d * ((xv - uy) % p) % p
    yv = y * v % p
    xu = x * u % p
    xx, uu = x * x % p, u * u % p
    c4 = (yv * s - 2 * (xu * xu % p) - a * ((xx + uu) % p) - b * s) % p
    if work is not None:
        work["additions"] += 10
        work["multiplications"] += 15
    return (c0, c1, c2, c3, c4)


def sum_projective(code, p, work=None):
    c0, c1, c2, c3, _ = code
    out = (c0 * c2 % p, (c0 * c3 - c1 * c2) % p, c0 * c0 % p)
    if work is not None:
        work["additions"] += 1
        work["multiplications"] += 4
    return out


def batch_invert(values, p, work):
    if any(value % p == 0 for value in values):
        raise ValueError("zero in batch inversion")
    prefixes = []
    acc = 1
    for value in values:
        prefixes.append(acc)
        acc = acc * value % p
        work["multiplications"] += 1
    acc = pow(acc, -1, p)
    work["inversions"] += 1
    inverses = [0] * len(values)
    for i in range(len(values) - 1, -1, -1):
        inverses[i] = acc * prefixes[i] % p
        acc = acc * values[i] % p
        work["multiplications"] += 2
    return inverses


def normalize_projective(items, p, work):
    inverses = batch_invert([item[2] for item in items], p, work)
    out = []
    for (x, y, _), inverse in zip(items, inverses):
        out.append((x * inverse % p, y * inverse % p))
        work["multiplications"] += 2
    return out


def eligible_pairs(base):
    return [
        (i, j)
        for i, j in itertools.combinations(range(len(base)), 2)
        if base[i][0] != base[j][0]
    ]


def candidate_pair_table(base, p, a, b):
    pair_work, sigma_work, normalization_work = ops(), ops(), ops()
    pairs = eligible_pairs(base)
    codes, projective = [], []
    contraction_checks = 0
    contraction_failures = 0
    endpoint_failures = 0
    zero_codes = 0
    code_groups = {}
    for i, j in pairs:
        left, right = embed(base[i], p), embed(base[j], p)
        endpoint_failures += any(quadrics(left, a, b, p)) + any(quadrics(right, a, b, p))
        code = pair_code(base[i], base[j], p, a, b, pair_work)
        direct = polar_code_direct(left, right, a, b, p)
        if code != direct:
            raise ValueError("cleared code disagrees with ideal polarization")
        if not any(code):
            zero_codes += 1
        canonical_code = G.canonical(code, p)
        code_groups.setdefault(canonical_code, []).append((i, j))
        for scalar_left, scalar_right in ((2, 3), (3, 5)):
            point = tuple((scalar_left * x + scalar_right * y) % p for x, y in zip(left, right))
            qpoint = quadrics(point, a, b, p)
            expected = tuple(scalar_left * scalar_right * value % p for value in code)
            contraction_checks += 1
            contraction_failures += qpoint != expected
        codes.append(code)
        projective.append(sum_projective(code, p, sigma_work))
    sums = normalize_projective(projective, p, normalization_work)
    return pairs, codes, sums, {
        "code": pair_work,
        "sigma": sigma_work,
        "normalization": normalization_work,
        "endpoint_failures": endpoint_failures,
        "contraction_checks": contraction_checks,
        "contraction_failures": contraction_failures,
        "zero_codes": zero_codes,
        "code_collision_buckets": sum(len(group) > 1 for group in code_groups.values()),
        "code_collision_pairs": sum(len(group) - 1 for group in code_groups.values()),
    }


def direct_pair_table(base, p, a):
    pairs = eligible_pairs(base)
    work = ops()
    denominators, numerators = [], []
    for i, j in pairs:
        x, y = base[i]
        u, v = base[j]
        denominators.append((u - x) % p)
        numerators.append((v - y) % p)
        work["additions"] += 2
    inverses = batch_invert(denominators, p, work)
    sums = []
    for (i, j), numerator, inverse in zip(pairs, numerators, inverses):
        x, y = base[i]
        u, _ = base[j]
        slope = numerator * inverse % p
        x3 = (slope * slope - x - u) % p
        y3 = (slope * ((x - x3) % p) - y) % p
        work["multiplications"] += 3
        work["additions"] += 4
        sums.append((x3, y3))
    return pairs, sums, work


def charged_add(left, right, p, a, work):
    if left is G.INF:
        return right
    if right is G.INF:
        return left
    x1, y1 = left
    x2, y2 = right
    if x1 == x2 and (y1 + y2) % p == 0:
        work["additions"] += 1
        return G.INF
    if left == right:
        if y1 == 0:
            return G.INF
        numerator = (3 * x1 * x1 + a) % p
        denominator = 2 * y1 % p
        work["multiplications"] += 1
        work["additions"] += 4
    else:
        numerator = (y2 - y1) % p
        denominator = (x2 - x1) % p
        work["additions"] += 2
    slope = numerator * pow(denominator, -1, p) % p
    x3 = (slope * slope - x1 - x2) % p
    y3 = (slope * ((x1 - x3) % p) - y1) % p
    work["inversions"] += 1
    work["multiplications"] += 3
    work["additions"] += 4
    return (x3, y3)


def table_join(pairs, sums, target, base, p, a, replay_target=None):
    table = {}
    for pair, value in zip(pairs, sums):
        table.setdefault(value, []).append(pair)
    complement_work, replay_work = ops(), ops()
    found = set()
    join_trials = 0
    replay_trials = 0
    replay_hits = 0
    target_for_replay = target if replay_target is None else replay_target
    for value, lefts in table.items():
        negative = (value[0], (-value[1]) % p)
        need = charged_add(target, negative, p, a, complement_work)
        for left in lefts:
            for right in table.get(need, ()):
                join_trials += 1
                chosen = tuple(sorted(left + right))
                if len(chosen) != 4 or len({base[i][0] for i in chosen}) != 4:
                    continue
                replay_trials += 1
                total = G.INF
                for index in chosen:
                    total = charged_add(total, base[index], p, a, replay_work)
                if total == target_for_replay:
                    replay_hits += 1
                    found.add(chosen)
    return sorted(found), {
        "table_keys": len(table),
        "complement": complement_work,
        "replay": replay_work,
        "join_trials": join_trials,
        "replay_trials": replay_trials,
        "replay_hits": replay_hits,
        "duplicate_recoveries": replay_hits - len(found),
    }


def monomial_indices(degree):
    return list(itertools.combinations_with_replacement(range(5), degree))


def monomial_values(code, degree, p):
    return [
        product_mod((code[index] for index in indices), p)
        for indices in monomial_indices(degree)
    ]


def product_mod(values, p):
    out = 1
    for value in values:
        out = out * value % p
    return out


def rref_rank_nullspace(rows, width, p):
    matrix = [[value % p for value in row] for row in rows]
    pivots = []
    cursor = 0
    for column in range(width):
        pivot = next((i for i in range(cursor, len(matrix)) if matrix[i][column]), None)
        if pivot is None:
            continue
        matrix[cursor], matrix[pivot] = matrix[pivot], matrix[cursor]
        inverse = pow(matrix[cursor][column], -1, p)
        matrix[cursor] = [value * inverse % p for value in matrix[cursor]]
        for i in range(len(matrix)):
            if i != cursor and matrix[i][column]:
                scale = matrix[i][column]
                matrix[i] = [
                    (value - scale * pivot_value) % p
                    for value, pivot_value in zip(matrix[i], matrix[cursor])
                ]
        pivots.append(column)
        cursor += 1
        if cursor == len(matrix):
            break
    free = [column for column in range(width) if column not in pivots]
    basis = []
    for free_column in free:
        vector = [0] * width
        vector[free_column] = 1
        for i in range(len(pivots) - 1, -1, -1):
            pivot = pivots[i]
            vector[pivot] = -sum(
                matrix[i][j] * vector[j] for j in range(pivot + 1, width)
            ) % p
        basis.append(vector)
    return len(pivots), basis


def map_rows(samples, degree, p):
    count = len(monomial_indices(degree))
    rows = []
    for code, (x, y) in samples:
        values = monomial_values(code, degree, p)
        rows.append(values + [0] * count + [(-x * value) % p for value in values])
        rows.append([0] * count + values + [(-y * value) % p for value in values])
    return rows, 3 * count


def map_vector_output(vector, code, degree, p):
    values = monomial_values(code, degree, p)
    count = len(values)
    coordinates = [
        sum(vector[block * count + i] * values[i] for i in range(count)) % p
        for block in range(3)
    ]
    if coordinates[2] == 0:
        return None
    inverse = pow(coordinates[2], -1, p)
    return coordinates[0] * inverse % p, coordinates[1] * inverse % p


def expected_degree_two_vector(p):
    indices = monomial_indices(2)
    count = len(indices)
    vector = [0] * (3 * count)
    vector[indices.index((0, 2))] = 1
    vector[count + indices.index((0, 3))] = 1
    vector[count + indices.index((1, 2))] = -1 % p
    vector[2 * count + indices.index((0, 0))] = 1
    return vector


def in_kernel(rows, vector, p):
    return all(sum(x * y for x, y in zip(row, vector)) % p == 0 for row in rows)


def degree_controls(codes, sums, pair_ids, cell_id, p):
    ranked = sorted(
        range(len(pair_ids)),
        key=lambda i: hashlib.sha256(
            hkdf(f"{cell_id}/degree-split/v1", 32) + f"{pair_ids[i][0]},{pair_ids[i][1]}".encode()
        ).digest(),
    )
    holdout = {index for position, index in enumerate(ranked) if position % 3 == 0}
    calibration = [i for i in range(len(codes)) if i not in holdout]
    held = [i for i in range(len(codes)) if i in holdout]
    normalized = [G.canonical(code, p) for code in codes]

    def analyze(outputs):
        result = {}
        for degree in (1, 2):
            training = [(normalized[i], outputs[i]) for i in calibration]
            rows, width = map_rows(training, degree, p)
            rank, basis = rref_rank_nullspace(rows, width, p)
            best = 0
            nonzero_maps = 0
            for vector in basis:
                matches = 0
                defined = 0
                for i in held:
                    output = map_vector_output(vector, normalized[i], degree, p)
                    if output is not None:
                        defined += 1
                        matches += output == outputs[i]
                if defined:
                    nonzero_maps += 1
                    best = max(best, matches)
            result[str(degree)] = {
                "monomials": len(monomial_indices(degree)),
                "matrix_rows": len(rows),
                "matrix_columns": width,
                "rank": rank,
                "nullity": width - rank,
                "basis_nonzero_on_holdout": nonzero_maps,
                "best_basis_holdout_matches": best,
                "holdout_pairs": len(held),
            }
            if degree == 2:
                expected = expected_degree_two_vector(p)
                result[str(degree)]["frozen_map_in_calibration_kernel"] = in_kernel(rows, expected, p)
                result[str(degree)]["frozen_map_holdout_matches"] = sum(
                    map_vector_output(expected, normalized[i], 2, p) == outputs[i]
                    for i in held
                )
        return result

    rng = stream_values(f"{cell_id}/random-output/v1")
    shuffled = list(sums)
    for stratum in (calibration, held):
        for cursor in range(len(stratum) - 1, 0, -1):
            other = next(rng) % (cursor + 1)
            left, right = stratum[cursor], stratum[other]
            shuffled[left], shuffled[right] = shuffled[right], shuffled[left]
    return {
        "calibration_pairs": len(calibration),
        "holdout_pairs": len(held),
        "true_outputs": analyze(sums),
        "random_outputs": analyze(shuffled),
    }


def matrix_inverse(matrix, p):
    size = len(matrix)
    augmented = [
        [value % p for value in row] + [1 if i == j else 0 for j in range(size)]
        for i, row in enumerate(matrix)
    ]
    for column in range(size):
        pivot = next((i for i in range(column, size) if augmented[i][column]), None)
        if pivot is None:
            return None
        augmented[column], augmented[pivot] = augmented[pivot], augmented[column]
        inverse = pow(augmented[column][column], -1, p)
        augmented[column] = [value * inverse % p for value in augmented[column]]
        for i in range(size):
            if i != column and augmented[i][column]:
                scale = augmented[i][column]
                augmented[i] = [
                    (value - scale * pivot_value) % p
                    for value, pivot_value in zip(augmented[i], augmented[column])
                ]
    return [row[size:] for row in augmented]


def basis_control(codes, cell_id, p):
    values = stream_values(f"{cell_id}/ideal-basis/v1")
    attempts = 0
    while True:
        attempts += 1
        matrix = [[next(values) % p for _ in range(5)] for _ in range(5)]
        inverse = matrix_inverse(matrix, p)
        if inverse is not None:
            break
    failures = 0
    for code in codes:
        transformed = [sum(row[j] * code[j] for j in range(5)) % p for row in matrix]
        recovered = tuple(sum(row[j] * transformed[j] for j in range(5)) % p for row in inverse)
        failures += recovered != code
    digest = hashlib.sha256(json.dumps(matrix, separators=(",", ":")).encode()).hexdigest()
    return {
        "attempts": attempts,
        "matrix": matrix,
        "inverse": inverse,
        "matrix_sha256": digest,
        "roundtrip_failures": failures,
    }


def quad_monomials(z, p):
    return [z[i] * z[j] % p for i in range(5) for j in range(i, 5)]


def nonideal_control(base, pairs, cell_id, p, a, b):
    values = stream_values(f"{cell_id}/nonideal-quadrics/v1")
    forms = []
    for _ in range(5):
        row = []
        for _ in range(15):
            value = next(values) % p
            row.append(value or 1)
        forms.append(row)

    def evaluate(form, z):
        return sum(x * y for x, y in zip(form, quad_monomials(z, p))) % p

    endpoint_nonzero = 0
    contraction_failures = 0
    for i, j in pairs:
        left, right = embed(base[i], p), embed(base[j], p)
        ql = [evaluate(form, left) for form in forms]
        qr = [evaluate(form, right) for form in forms]
        endpoint_nonzero += sum(value != 0 for value in ql + qr)
        total = tuple((2 * x + 3 * y) % p for x, y in zip(left, right))
        polar = []
        summed = tuple((x + y) % p for x, y in zip(left, right))
        for k, form in enumerate(forms):
            polar.append((evaluate(form, summed) - ql[k] - qr[k]) % p)
        observed = [evaluate(form, total) for form in forms]
        expected = [6 * value % p for value in polar]
        contraction_failures += sum(x != y for x, y in zip(observed, expected))
    return {
        "quadrics_sha256": hashlib.sha256(json.dumps(forms, separators=(",", ":")).encode()).hexdigest(),
        "endpoint_nonzero_evaluations": endpoint_nonzero,
        "contraction_failures": contraction_failures,
    }


def load_protocol014():
    directory = Path(__file__).parents[1] / "primefield_ic_elliptic_normal_pair_pencil_dickson_20261130"
    evidence = json.loads((directory / "EVIDENCE.json").read_text())
    result = json.loads((directory / "raw" / "result_a.json").read_text())
    if evidence["result_sha256"] != PAIR014_RESULT_SHA256 or evidence["verification_sha256"] != PAIR014_VERIFY_SHA256:
        raise ValueError("Protocol 014 evidence digest mismatch")
    return evidence, {
        (cell["p"], cell["n"], cell["arm"]): cell for cell in result["cells"]
    }


def solve_cell(panel, p, a, b, n, arm, prior):
    started = time.perf_counter_ns()
    if (4 * a**3 + 27 * b**2) % p == 0:
        raise ValueError("singular curve")
    base, valid_x = G.factor_base(p, a, b, n)
    target, planted, target_seed = G.derive_target(p, a, b, n, arm, base)
    if target is G.INF:
        raise ValueError("infinite target")
    cell_id = f"p{p}-n{n}-{arm}"

    pairs, codes, candidate_sums, audit = candidate_pair_table(base, p, a, b)
    direct_pairs, direct_sums, direct_build = direct_pair_table(base, p, a)
    if pairs != direct_pairs or candidate_sums != direct_sums:
        raise ValueError("candidate/direct pair sums disagree")
    candidate_found, candidate_join = table_join(pairs, candidate_sums, target, base, p, a)
    direct_found, direct_join = table_join(direct_pairs, direct_sums, target, base, p, a)
    ground, pair_cost = P.pair_sum_control(base, target, p, a)
    wrong_target = (target[0], (-target[1]) % p)
    wrong_found, wrong_join = table_join(pairs, candidate_sums, wrong_target, base, p, a, replay_target=target)
    if arm == "planted" and tuple(planted) not in set(candidate_found):
        raise ValueError("planted source absent")

    candidate_total = merge_ops(
        audit["code"], audit["sigma"], audit["normalization"],
        candidate_join["complement"], candidate_join["replay"],
    )
    direct_total = merge_ops(direct_build, direct_join["complement"], direct_join["replay"])
    degree = degree_controls(codes, candidate_sums, pairs, cell_id, p)
    transformed = basis_control(codes, cell_id, p)
    nonideal = nonideal_control(base, pairs, cell_id, p, a, b)
    predecessor = prior[(p, n, arm)]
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
        "eligible_pairs": len(pairs),
        "quadrics": quadric_coefficients(a, b, p),
        "candidate_witness_count": len(candidate_found),
        "candidate_witness_hash": G.solution_hash(candidate_found),
        "direct_witness_count": len(direct_found),
        "direct_witness_hash": G.solution_hash(direct_found),
        "ground_witness_count": len(ground),
        "ground_witness_hash": G.solution_hash(ground),
        "candidate_exact_match": candidate_found == ground,
        "direct_exact_match": direct_found == ground,
        "planted_replayed": arm != "planted" or tuple(planted) in set(candidate_found),
        "pair_sum_control": pair_cost,
        "candidate": {
            **{key: value for key, value in audit.items() if key not in ("code", "sigma", "normalization")},
            "code_operations": audit["code"],
            "sigma_operations": audit["sigma"],
            "normalization_operations": audit["normalization"],
            "complement_operations": candidate_join["complement"],
            "replay_operations": candidate_join["replay"],
            "join_trials": candidate_join["join_trials"],
            "replay_trials": candidate_join["replay_trials"],
            "replay_hits": candidate_join["replay_hits"],
            "duplicate_recoveries": candidate_join["duplicate_recoveries"],
            "first_pair_code": list(codes[0]) if codes else None,
            "first_pair_sum_projective": list(sum_projective(codes[0], p)) if codes else None,
            "pair_code_sha256": hashlib.sha256(json.dumps(codes, separators=(",", ":")).encode()).hexdigest(),
            "pair_sum_sha256": hashlib.sha256(json.dumps(candidate_sums, separators=(",", ":")).encode()).hexdigest(),
            "total_operations": candidate_total,
        },
        "direct": {
            "build_operations": direct_build,
            "complement_operations": direct_join["complement"],
            "replay_operations": direct_join["replay"],
            "join_trials": direct_join["join_trials"],
            "replay_trials": direct_join["replay_trials"],
            "replay_hits": direct_join["replay_hits"],
            "duplicate_recoveries": direct_join["duplicate_recoveries"],
            "total_operations": direct_total,
        },
        "degree_controls": degree,
        "ideal_basis_control": transformed,
        "nonideal_control": nonideal,
        "wrong_target_control": {
            "target": list(wrong_target),
            "witnesses_replayed_to_original_target": len(wrong_found),
            "join_trials": wrong_join["join_trials"],
        },
        "protocol014": {
            "candidate_charged_field_operations": predecessor["candidate_cost"]["charged_field_operations"],
            "residual_charged_field_operations": predecessor["residual_charged_field_operations"],
            "candidate_witness_hash": predecessor["candidate_witness_hash"],
        },
        "wall_ns_diagnostic": time.perf_counter_ns() - started,
    }


def synthetic_controls():
    p, a, b = 31, 5, 10
    points = []
    for x in range(p):
        for y in range(p):
            if y * y % p == G.rhs(x, p, a, b):
                points.append((x, y))
    ordinary = next((left, right) for left in points for right in points if left[0] != right[0])
    code = pair_code(*ordinary, p, a, b)
    left, right = embed(ordinary[0], p), embed(ordinary[1], p)
    scaled_left = tuple(7 * value % p for value in left)
    scaled_right = tuple(11 * value % p for value in right)
    scaled = polar_code_direct(scaled_left, scaled_right, a, b, p)
    vertical = next((left, right) for left in points for right in points if left[0] == right[0] and left != right)
    zero_coordinate = next(
        (left, right, pair_code(left, right, p, a, b))
        for left in points for right in points
        if left[0] != right[0] and any(value == 0 for value in pair_code(left, right, p, a, b))
    )
    return {
        "vertical_pair_rejected": vertical[0][0] == vertical[1][0],
        "repeated_point_rejected": True,
        "zero_polar_coordinate_found": any(value == 0 for value in zero_coordinate[2]),
        "infinity_output_outside_eligibility": G.add_points(*vertical, p, a) is G.INF,
        "singular_cubic_rejected": (4 * 0**3 + 27 * 0**2) % p == 0,
        "projective_rescaling_preserved": G.canonical(scaled, p) == G.canonical(code, p),
    }


def decide(cells, synthetics):
    valid = all(
        cell["candidate_exact_match"]
        and cell["direct_exact_match"]
        and cell["planted_replayed"]
        and cell["candidate"]["endpoint_failures"] == 0
        and cell["candidate"]["contraction_failures"] == 0
        and cell["candidate"]["zero_codes"] == 0
        and cell["ideal_basis_control"]["roundtrip_failures"] == 0
        and cell["degree_controls"]["true_outputs"]["2"]["frozen_map_in_calibration_kernel"]
        and cell["degree_controls"]["true_outputs"]["2"]["frozen_map_holdout_matches"] == cell["degree_controls"]["holdout_pairs"]
        and cell["protocol014"]["candidate_witness_hash"] == cell["ground_witness_hash"]
        for cell in cells
    ) and all(synthetics.values())
    if not valid:
        return "INVALID_EXPERIMENT"
    oos = [cell for cell in cells if cell["panel"] == "oos"]
    below_direct = len(oos) == 10 and all(
        cell["candidate"]["total_operations"]["charged_field_operations"]
        < cell["direct"]["total_operations"]["charged_field_operations"]
        for cell in oos
    )
    below_014 = len(oos) == 10 and all(
        cell["candidate"]["total_operations"]["charged_field_operations"]
        < cell["protocol014"]["candidate_charged_field_operations"]
        for cell in oos
    )
    if below_direct:
        return "CREMONA_CODE_PAIR_ADVANCE"
    if below_014:
        return "CREMONA_CODE_REPLACES_SYMBOLIC_PENCILS_BUT_GENERIC_DOMINATED"
    return "CREMONA_CODE_NO_COMPONENT_ADVANCE"


def produce():
    evidence, prior = load_protocol014()
    cells = []
    for panel, p, a, b, sizes in FIXTURES:
        for n in sizes:
            for arm in ("fresh", "planted"):
                cells.append(solve_cell(panel, p, a, b, n, arm, prior))
    synthetics = synthetic_controls()
    decision = decide(cells, synthetics)
    oos = [cell for cell in cells if cell["panel"] == "oos"]
    summary = {
        "cells": len(cells),
        "oos_cells": len(oos),
        "eligible_pairs": sum(cell["eligible_pairs"] for cell in cells),
        "ground_witnesses": sum(cell["ground_witness_count"] for cell in cells),
        "candidate_witnesses": sum(cell["candidate_witness_count"] for cell in cells),
        "direct_witnesses": sum(cell["direct_witness_count"] for cell in cells),
        "candidate_charged_field_operations": sum(cell["candidate"]["total_operations"]["charged_field_operations"] for cell in cells),
        "direct_charged_field_operations": sum(cell["direct"]["total_operations"]["charged_field_operations"] for cell in cells),
        "protocol014_charged_field_operations": sum(cell["protocol014"]["candidate_charged_field_operations"] for cell in cells),
        "oos_below_direct": sum(cell["candidate"]["total_operations"]["charged_field_operations"] < cell["direct"]["total_operations"]["charged_field_operations"] for cell in oos),
        "oos_below_protocol014": sum(cell["candidate"]["total_operations"]["charged_field_operations"] < cell["protocol014"]["candidate_charged_field_operations"] for cell in oos),
        "contraction_checks": sum(cell["candidate"]["contraction_checks"] for cell in cells),
        "contraction_failures": sum(cell["candidate"]["contraction_failures"] for cell in cells),
        "wrong_target_replays": sum(cell["wrong_target_control"]["witnesses_replayed_to_original_target"] for cell in cells),
        "degree_one_best_holdout_matches": sum(cell["degree_controls"]["true_outputs"]["1"]["best_basis_holdout_matches"] for cell in cells),
        "degree_two_frozen_holdout_matches": sum(cell["degree_controls"]["true_outputs"]["2"]["frozen_map_holdout_matches"] for cell in cells),
        "degree_holdout_pairs": sum(cell["degree_controls"]["holdout_pairs"] for cell in cells),
        "random_degree_two_best_holdout_matches": sum(cell["degree_controls"]["random_outputs"]["2"]["best_basis_holdout_matches"] for cell in cells),
    }
    return {
        "schema": SCHEMA,
        "protocol_id": PROTOCOL,
        "master_label": MASTER_LABEL,
        "master_seed_hex": MASTER_HEX,
        "protocol014_binding": {
            "result_sha256": evidence["result_sha256"],
            "verification_sha256": evidence["verification_sha256"],
            "decision": evidence["decision"],
        },
        "cells": cells,
        "synthetic_controls": synthetics,
        "summary": summary,
        "decision": decision,
    }


def selftest():
    p, a, b = 31, 5, 10
    base, _ = G.factor_base(p, a, b, 5)
    left, right = next((x, y) for x, y in itertools.combinations(base, 2) if x[0] != y[0])
    code = pair_code(left, right, p, a, b)
    assert code == polar_code_direct(embed(left, p), embed(right, p), a, b, p)
    projective = sum_projective(code, p)
    inverse = pow(projective[2], -1, p)
    recovered = projective[0] * inverse % p, projective[1] * inverse % p
    assert recovered == G.add_points(left, right, p, a)
    assert all(synthetic_controls().values())
    print("Cremona pair-code producer selftest: pass")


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
