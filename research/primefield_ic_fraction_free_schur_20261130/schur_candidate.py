#!/usr/bin/env python3
"""Protocol 018 producer: frozen Schur charts and exact controls."""

from __future__ import annotations

import argparse
import hashlib
import hmac
import importlib.util
import itertools
import json
from pathlib import Path

import sympy as S


PROTOCOL = "PRIMEFIELD-IC-FRACTION-FREE-SCHUR-018"
SCHEMA = "primefield-ic-fraction-free-schur/v1"
MASTER = bytes.fromhex("275c961d3a8402e44bfcec2dab92329f97366320798f022258b0f39aaa8e84dd")
ROOT = Path(__file__).resolve().parents[1]
FIXTURES = {31: (5, 10), 61: (6, 29), 101: (8, 15)}
CHARTS = 16


class Failure(Exception):
    pass


def require(value, message):
    if not value:
        raise Failure(message)


def load_geometry():
    path = ROOT / "primefield_ic_elliptic_normal_secant_20261130/verify.py"
    spec = importlib.util.spec_from_file_location("protocol004_geometry_schur", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


GEOMETRY = load_geometry()


def digest_json(value):
    payload = json.dumps(value, sort_keys=True, separators=(",", ":")).encode()
    return hashlib.sha256(payload).hexdigest()


def zeros(rows, columns):
    return [[0 for _ in range(columns)] for _ in range(rows)]


def identity(size):
    out = zeros(size, size)
    for i in range(size):
        out[i][i] = 1
    return out


def matmul(left, right, p):
    require(len(left[0]) == len(right), "matrix dimensions")
    out = zeros(len(left), len(right[0]))
    for i in range(len(left)):
        for k in range(len(right)):
            if left[i][k] % p:
                for j in range(len(right[0])):
                    out[i][j] = (out[i][j] + left[i][k] * right[k][j]) % p
    return out


def matrix_rank(matrix, p):
    if not matrix:
        return 0
    work = [[value % p for value in row] for row in matrix]
    row = 0
    for column in range(len(work[0])):
        pivot = next((i for i in range(row, len(work)) if work[i][column]), None)
        if pivot is None:
            continue
        work[row], work[pivot] = work[pivot], work[row]
        inverse = pow(work[row][column], -1, p)
        work[row] = [value * inverse % p for value in work[row]]
        for i in range(len(work)):
            if i == row or not work[i][column]:
                continue
            scale = work[i][column]
            work[i] = [(x - scale * y) % p for x, y in zip(work[i], work[row])]
        row += 1
        if row == len(work):
            break
    return row


def determinant_mod(matrix, p):
    if not matrix:
        return 1
    require(len(matrix) == len(matrix[0]), "determinant square")
    work = [[value % p for value in row] for row in matrix]
    value = 1
    for column in range(len(work)):
        pivot = next((i for i in range(column, len(work)) if work[i][column]), None)
        if pivot is None:
            return 0
        if pivot != column:
            work[column], work[pivot] = work[pivot], work[column]
            value = -value
        pivot_value = work[column][column]
        value = value * pivot_value % p
        inverse = pow(pivot_value, -1, p)
        for i in range(column + 1, len(work)):
            scale = work[i][column] * inverse % p
            for j in range(column + 1, len(work)):
                work[i][j] = (work[i][j] - scale * work[column][j]) % p
    return value % p


def hmac_word(message):
    return int.from_bytes(hmac.new(MASTER, message.encode(), hashlib.sha256).digest(), "big")


def chart_word(p, d, chart, side, factor, entry):
    message = (
        f"primefield-ic-fraction-free-schur/chart/v1\0"
        f"{p}/{d}/{chart}/{side}/{factor}/{entry}"
    )
    return hmac_word(message)


def chart_preconditioner(p, d, chart, side):
    require(0 <= chart < CHARTS and side in ("left", "right"), "chart domain")
    permutation = list(range(d))
    entry = 0
    for end in range(d - 1, 0, -1):
        choice = chart_word(p, d, chart, side, "permutation", entry) % (end + 1)
        permutation[end], permutation[choice] = permutation[choice], permutation[end]
        entry += 1
    pi = zeros(d, d)
    for row, column in enumerate(permutation):
        pi[row][column] = 1
    lower = identity(d)
    upper = identity(d)
    for row in range(d):
        for column in range(row):
            lower[row][column] = chart_word(
                p, d, chart, side, "lower", row * d + column
            ) % p
        for column in range(row + 1, d):
            upper[row][column] = chart_word(
                p, d, chart, side, "upper", row * d + column
            ) % p
    out = matmul(matmul(pi, lower, p), upper, p)
    require(matrix_rank(out, p) == d, "invertible preconditioner")
    return out


def transform_pencil(coefficients, p, chart):
    d = len(coefficients[0])
    left = chart_preconditioner(p, d, chart, "left")
    right = chart_preconditioner(p, d, chart, "right")
    transformed = [matmul(matmul(left, matrix, p), right, p) for matrix in coefficients]
    return transformed, left, right


def evaluate_pencil(coefficients, triple, p):
    weights = (1,) + tuple(triple)
    d = len(coefficients[0])
    return [
        [sum(weights[k] * coefficients[k][i][j] for k in range(4)) % p
         for j in range(d)]
        for i in range(d)
    ]


def bordered(matrix, r, out_row, out_column):
    rows = list(range(r)) + [r + out_row]
    columns = list(range(r)) + [r + out_column]
    return [[matrix[i][j] for j in columns] for i in rows]


def numeric_chart_predicate(transformed, triple, p):
    matrix = evaluate_pencil(transformed, triple, p)
    d = len(matrix)
    r = d - 4
    pivot = [row[:r] for row in matrix[:r]]
    determinant = determinant_mod(pivot, p)
    numerators = [
        determinant_mod(bordered(matrix, r, i, j), p)
        for i in range(4) for j in range(4)
    ]
    return determinant, numerators, determinant != 0 and not any(numerators)


def toy_value(toy_id, component, index, p, retry=0):
    message = (
        f"primefield-ic-fraction-free-schur/toy/v1\0"
        f"{toy_id}/{component}/{index}/retry/{retry}"
    )
    return hmac_word(message) % p


def toy_matrix(toy_id, component, rows, columns, p, retry=0):
    return [
        [toy_value(toy_id, component, i * columns + j, p, retry)
         for j in range(columns)]
        for i in range(rows)
    ]


def toy_pencil(toy_id, p, d, r):
    matrices = [toy_matrix(toy_id, f"M{i}", d, d, p) for i in range(1, 4)]
    planted = tuple(toy_value(toy_id, "planted_t", i, p) for i in range(3))
    retry_x = 0
    while True:
        x = toy_matrix(toy_id, "X", d, r, p, retry_x)
        if matrix_rank(x, p) == r:
            break
        retry_x += 1
    retry_y = 0
    while True:
        y = toy_matrix(toy_id, "Y", r, d, p, retry_y)
        if matrix_rank(y, p) == r:
            break
        retry_y += 1
    planted_matrix = matmul(x, y, p)
    m0 = [
        [
            (planted_matrix[i][j]
             - sum(planted[k] * matrices[k][i][j] for k in range(3))) % p
            for j in range(d)
        ]
        for i in range(d)
    ]
    return [m0] + matrices, planted, retry_x, retry_y


def singular_chart_control(p=11, r=4):
    d = r + 4
    matrix = zeros(d, d)
    for i in range(r):
        matrix[i][i] = 1
    valid_det = determinant_mod([row[:r] for row in matrix[:r]], p)
    valid_nums = [determinant_mod(bordered(matrix, r, i, j), p)
                  for i in range(4) for j in range(4)]
    order = list(range(d))
    order[r - 1], order[r] = order[r], order[r - 1]
    forced = [[matrix[order[i]][order[j]] for j in range(d)] for i in range(d)]
    forced_det = determinant_mod([row[:r] for row in forced[:r]], p)
    forced_nums = [determinant_mod(bordered(forced, r, i, j), p)
                   for i in range(4) for j in range(4)]
    require(valid_det != 0 and not any(valid_nums), "valid singular control")
    require(forced_det == 0 and not any(forced_nums), "forced singular numerator control")
    return {
        "p": p,
        "d": d,
        "rank": r,
        "valid": {"determinant": valid_det, "numerators": valid_nums, "accept": True},
        "forced_singular": {
            "determinant": forced_det,
            "numerators": forced_nums,
            "accept": False,
        },
    }


def toy_control(toy_id, p, d, r):
    coefficients, planted, retry_x, retry_y = toy_pencil(toy_id, p, d, r)
    charts = [transform_pencil(coefficients, p, chart)[0] for chart in range(CHARTS)]
    exact = []
    covered = []
    chart_hits = [0] * CHARTS
    false_positives = []
    for triple in itertools.product(range(p), repeat=3):
        rank = matrix_rank(evaluate_pencil(coefficients, triple, p), p)
        if rank == r:
            exact.append(triple)
        accepted = []
        for chart, transformed in enumerate(charts):
            _, _, match = numeric_chart_predicate(transformed, triple, p)
            if match:
                accepted.append(chart)
                chart_hits[chart] += 1
        if accepted:
            covered.append(triple)
            if rank != r:
                false_positives.append((triple, rank, accepted))
    require(not false_positives, "toy false positive")
    require(exact == covered, "toy chart miss")
    require(planted in exact, "toy planted point")
    return {
        "toy_id": toy_id,
        "p": p,
        "d": d,
        "rank": r,
        "planted": list(planted),
        "x_retry": retry_x,
        "y_retry": retry_y,
        "coefficient_digest": digest_json(coefficients),
        "rank_r_count": len(exact),
        "rank_r_triples": [list(row) for row in exact],
        "covered_count": len(covered),
        "chart_hits": chart_hits,
        "false_positive_count": 0,
        "exact_match": True,
    }


def toy_controls():
    rows = [
        toy_control("toy-p7-d6-nullity4", 7, 6, 2),
        toy_control("toy-p11-d8-nullity4", 11, 8, 4),
    ]
    return {
        "schema": SCHEMA,
        "protocol_id": PROTOCOL,
        "kind": "toy_controls",
        "charts": CHARTS,
        "toys": rows,
        "singular_chart": singular_chart_control(),
        "decision": "TOY_CONTROLS_PASS",
    }


def polynomial_multiply(left, right):
    out = [0] * (len(left) + len(right) - 1)
    for i, u in enumerate(left):
        for j, v in enumerate(right):
            out[i + j] += u * v
    return out


def factor_base_modulus(valid_x, p):
    modulus = [1]
    for x in valid_x:
        out = [0] * (len(modulus) + 1)
        for i, value in enumerate(modulus):
            out[i] = (out[i] - x * value) % p
            out[i + 1] = (out[i + 1] + value) % p
        modulus = out
    return modulus


def reduce_modulus(values, modulus, p):
    degree = len(modulus) - 1
    work = [int(value) % p for value in values]
    while len(work) > degree:
        leading = work[-1] % p
        shift = len(work) - len(modulus)
        if leading:
            for j, value in enumerate(modulus):
                work[shift + j] = (work[shift + j] - leading * value) % p
        work.pop()
    return work + [0] * (degree - len(work))


def multiplication_block(values, modulus, p):
    degree = len(modulus) - 1
    matrix = zeros(degree, degree)
    for column in range(degree):
        image = reduce_modulus([0] * column + list(values), modulus, p)
        for row, value in enumerate(image):
            matrix[row][column] = value
    return matrix


def multiplication_matrix(p, a, b, valid_x, target, triple):
    a1, a2, b0 = triple
    r, s = target
    a0 = (s * (r + b0) - a1 * r - a2 * r * r) % p
    poly_a = [a0, a1, a2]
    poly_b = [b0, 1]
    poly_bf = [value % p for value in polynomial_multiply(poly_b, [b, a, 0, 1])]
    modulus = factor_base_modulus(valid_x, p)
    ma = multiplication_block(poly_a, modulus, p)
    mb = multiplication_block(poly_b, modulus, p)
    mbf = multiplication_block(poly_bf, modulus, p)
    degree = len(valid_x)
    return [ma[row] + mbf[row] for row in range(degree)] + [
        mb[row] + ma[row] for row in range(degree)
    ]


def curve_pencil(p, n, arm):
    require(p in FIXTURES and n in (5, 10) and arm in ("fresh", "planted"), "cell")
    a, b = FIXTURES[p]
    base, valid_x = GEOMETRY.factor_base(p, a, b, n)
    target, planted, target_seed = GEOMETRY.derive_target(p, a, b, n, arm, base)
    zero = multiplication_matrix(p, a, b, valid_x, target, (0, 0, 0))
    coefficients = [zero]
    for triple in ((1, 0, 0), (0, 1, 0), (0, 0, 1)):
        value = multiplication_matrix(p, a, b, valid_x, target, triple)
        coefficients.append([
            [(value[i][j] - zero[i][j]) % p for j in range(len(zero))]
            for i in range(len(zero))
        ])
    return coefficients, a, b, target, planted, target_seed, base, valid_x


def solve_affine(rows, rhs, p):
    work = [[value % p for value in row] + [rhs[i] % p]
            for i, row in enumerate(rows)]
    pivots = []
    row = 0
    for column in range(3):
        pivot = next((i for i in range(row, len(work)) if work[i][column]), None)
        if pivot is None:
            continue
        work[row], work[pivot] = work[pivot], work[row]
        inverse = pow(work[row][column], -1, p)
        work[row] = [value * inverse % p for value in work[row]]
        for i in range(len(work)):
            if i == row or not work[i][column]:
                continue
            scale = work[i][column]
            work[i] = [(x - scale * y) % p for x, y in zip(work[i], work[row])]
        pivots.append(column)
        row += 1
    if len(pivots) != 3 or any(not any(line[:3]) and line[3] for line in work):
        return None
    answer = [0, 0, 0]
    for i, column in enumerate(pivots):
        answer[column] = work[i][3]
    if any((sum(x * y for x, y in zip(line, answer)) - value) % p
           for line, value in zip(rows, rhs)):
        return None
    return tuple(answer)


def witness_parameters(base, ids, target, p):
    r, s = target
    rows = []
    rhs = []
    for index in ids:
        x, y = base[index]
        rows.append(((x - r) % p, (x * x - r * r) % p, (s + y) % p))
        rhs.append(-(s * r + x * y) % p)
    return solve_affine(rows, rhs, p)


def random_nonzero(p, n, arm, coefficient, row, column):
    retry = 0
    while True:
        message = (
            f"primefield-ic-fraction-free-schur/random-pencil/v1\0"
            f"{p}/{n}/{arm}/{coefficient}/{row}/{column}/retry/{retry}"
        )
        value = hmac_word(message) % p
        if value:
            return value
        retry += 1


def matched_random_pencil(coefficients, p, n, arm):
    return [
        [
            [random_nonzero(p, n, arm, k, i, j) if value else 0
             for j, value in enumerate(row)]
            for i, row in enumerate(matrix)
        ]
        for k, matrix in enumerate(coefficients)
    ]


def support_mask(coefficients):
    return [[[bool(value) for value in row] for row in matrix]
            for matrix in coefficients]


def curve_structure(p, n, arm):
    coefficients, a, b, target, planted, target_seed, base, valid_x = curve_pencil(p, n, arm)
    d = len(coefficients[0])
    r = d - 4
    charts = [transform_pencil(coefficients, p, chart)[0] for chart in range(CHARTS)]
    witnesses = []
    for ids in GEOMETRY.generic_witnesses(base, target, p, a):
        triple = witness_parameters(base, ids, target, p)
        require(triple is not None, "direct witness outside affine chart")
        rank = matrix_rank(evaluate_pencil(coefficients, triple, p), p)
        covered = []
        determinants = []
        for chart, transformed in enumerate(charts):
            determinant, _, match = numeric_chart_predicate(transformed, triple, p)
            determinants.append(determinant)
            if match:
                covered.append(chart)
        witnesses.append({
            "ids": list(ids),
            "parameters": list(triple),
            "rank": rank,
            "nullity": d - rank,
            "covered_charts": covered,
            "pivot_determinants": determinants,
        })
    exact_rank = all(row["rank"] == r for row in witnesses)
    coverage = all(row["covered_charts"] for row in witnesses)
    random_coefficients = matched_random_pencil(coefficients, p, n, arm)
    return {
        "schema": SCHEMA,
        "protocol_id": PROTOCOL,
        "kind": "curve_structure",
        "cell": {"p": p, "a": a, "b": b, "n": n, "arm": arm},
        "target": list(target),
        "target_seed": target_seed,
        "planted_ids": planted,
        "base_points": len(base),
        "base_x": len(valid_x),
        "dimension": d,
        "declared_rank": r,
        "pencil_digest": digest_json(coefficients),
        "random_pencil_digest": digest_json(random_coefficients),
        "witnesses": witnesses,
        "witness_hash": GEOMETRY.solution_hash([tuple(row["ids"]) for row in witnesses]),
        "exact_rank_pass": exact_rank,
        "coverage_pass": coverage,
        "decision": "STRUCTURE_PASS" if exact_rank and coverage else "STRUCTURE_INVALID",
    }


def reduce_expr(value, variables, p):
    return S.Poly(S.expand(value), *variables, modulus=p).as_expr()


def poly_terms(value, variables, p):
    return len(S.Poly(value, *variables, modulus=p).terms())


def empty_work():
    return {
        "determinants": 0,
        "swaps": 0,
        "polynomial_additions": 0,
        "polynomial_multiplications": 0,
        "exact_divisions": 0,
        "max_live_terms": 0,
    }


def merge_work(target, source):
    for key, value in source.items():
        if key == "max_live_terms":
            target[key] = max(target[key], value)
        else:
            target[key] += value


def bareiss_det(matrix, variables, p):
    size = len(matrix)
    require(size == 0 or size == len(matrix[0]), "symbolic determinant square")
    work_count = empty_work()
    work_count["determinants"] = 1
    if size == 0:
        return S.Integer(1), work_count
    if size == 1:
        answer = reduce_expr(matrix[0][0], variables, p)
        work_count["max_live_terms"] = poly_terms(answer, variables, p)
        return answer, work_count
    work = [[reduce_expr(value, variables, p) for value in row] for row in matrix]
    previous = S.Integer(1)
    sign = 1
    for k in range(size - 1):
        pivot_row = next((i for i in range(k, size)
                          if not S.Poly(work[i][k], *variables, modulus=p).is_zero), None)
        require(pivot_row is not None, "zero symbolic pivot column")
        if pivot_row != k:
            work[k], work[pivot_row] = work[pivot_row], work[k]
            sign = -sign
            work_count["swaps"] += 1
        pivot = work[k][k]
        for i in range(k + 1, size):
            for j in range(k + 1, size):
                left = reduce_expr(work[i][j] * pivot, variables, p)
                right = reduce_expr(work[i][k] * work[k][j], variables, p)
                work_count["polynomial_multiplications"] += 2
                numerator = reduce_expr(left - right, variables, p)
                work_count["polynomial_additions"] += 1
                if k:
                    numerator_poly = S.Poly(numerator, *variables, modulus=p)
                    previous_poly = S.Poly(previous, *variables, modulus=p)
                    work[i][j] = numerator_poly.exquo(previous_poly).as_expr()
                    work_count["exact_divisions"] += 1
                else:
                    work[i][j] = numerator
                work_count["max_live_terms"] = max(
                    work_count["max_live_terms"],
                    poly_terms(work[i][j], variables, p),
                )
        previous = pivot
    answer = reduce_expr(sign * work[-1][-1], variables, p)
    return answer, work_count


def symbolic_matrix(transformed, variables):
    weights = (1,) + tuple(variables)
    d = len(transformed[0])
    return [
        [sum(weights[k] * transformed[k][i][j] for k in range(4))
         for j in range(d)]
        for i in range(d)
    ]


def symbolic_chart(coefficients, p, chart):
    transformed, left, right = transform_pencil(coefficients, p, chart)
    a1, a2, b0 = S.symbols("a1 a2 b0")
    variables = (a1, a2, b0)
    matrix = symbolic_matrix(transformed, variables)
    d = len(matrix)
    r = d - 4
    pivot = [row[:r] for row in matrix[:r]]
    block_b = [row[r:] for row in matrix[:r]]
    block_c = [row[:r] for row in matrix[r:]]
    block_d = [row[r:] for row in matrix[r:]]
    det_a, block_work = bareiss_det(pivot, variables, p)
    adjugate = zeros(r, r)
    for i in range(r):
        for j in range(r):
            minor = [[pivot[row][column] for column in range(r) if column != i]
                     for row in range(r) if row != j]
            value, item_work = bareiss_det(minor, variables, p)
            merge_work(block_work, item_work)
            adjugate[i][j] = reduce_expr((-1 if (i + j) % 2 else 1) * value, variables, p)
    schur = []
    for i in range(4):
        row = []
        for j in range(4):
            cab = S.Integer(0)
            for u in range(r):
                for v in range(r):
                    term = reduce_expr(block_c[i][u] * adjugate[u][v], variables, p)
                    term = reduce_expr(term * block_b[v][j], variables, p)
                    cab = reduce_expr(cab + term, variables, p)
                    block_work["polynomial_multiplications"] += 2
                    block_work["polynomial_additions"] += 1
            value = reduce_expr(det_a * block_d[i][j] - cab, variables, p)
            block_work["polynomial_multiplications"] += 1
            block_work["polynomial_additions"] += 1
            block_work["max_live_terms"] = max(
                block_work["max_live_terms"], poly_terms(value, variables, p)
            )
            row.append(value)
        schur.append(row)
    bordered_values = []
    bordered_work = empty_work()
    for i in range(4):
        row = []
        for j in range(4):
            value, item_work = bareiss_det(bordered(matrix, r, i, j), variables, p)
            merge_work(bordered_work, item_work)
            row.append(value)
        bordered_values.append(row)
    equality = all(
        S.Poly(schur[i][j] - bordered_values[i][j], *variables, modulus=p).is_zero
        for i in range(4) for j in range(4)
    )
    require(equality, "Schur/bordered mismatch")
    equations = [schur[i][j] for i in range(4) for j in range(4)]
    stats = {
        "chart": chart,
        "left_digest": digest_json(left),
        "right_digest": digest_json(right),
        "transformed_digest": digest_json(transformed),
        "determinant_digest": digest_json(str(det_a)),
        "adjugate_digest": digest_json([str(value) for row in adjugate for value in row]),
        "determinant_degree": S.Poly(det_a, *variables, modulus=p).total_degree(),
        "determinant_terms": poly_terms(det_a, variables, p),
        "equation_degrees": [S.Poly(value, *variables, modulus=p).total_degree()
                             for value in equations],
        "equation_terms": [poly_terms(value, variables, p) for value in equations],
        "equation_digest": digest_json([str(value) for value in equations]),
        "bordered_digest": digest_json([str(value) for row in bordered_values for value in row]),
        "identity_pass": equality,
        "schur_work": block_work,
        "bordered_work": bordered_work,
    }
    return variables, det_a, equations, stats


def roots_from_basis(polynomials, variable, p, substitutions):
    usable = []
    for expression in polynomials:
        candidate = S.expand(expression.subs(substitutions))
        if candidate != 0 and candidate.free_symbols <= {variable}:
            usable.append(candidate)
    if not usable:
        return None, 0
    roots = []
    for value in range(p):
        if all(int(expression.subs(variable, value)) % p == 0 for expression in usable):
            roots.append(value)
    return roots, p * len(usable)


def solve_chart(p, n, arm, chart, random_control=False):
    coefficients, a, b, target, planted, target_seed, base, valid_x = curve_pencil(p, n, arm)
    curve_coefficients = coefficients
    curve_pencil_digest = digest_json(curve_coefficients)
    curve_support = support_mask(curve_coefficients)
    kind = "random_control" if random_control else "candidate"
    if random_control:
        coefficients = matched_random_pencil(coefficients, p, n, arm)
    input_support = support_mask(coefficients)
    require(input_support == curve_support, "random pencil support mismatch")
    variables, det_a, equations, construction = symbolic_chart(coefficients, p, chart)
    u = S.symbols("u")
    a1, a2, b0 = variables
    order = (u, a1, a2, b0)
    system = list(equations) + [reduce_expr(u * det_a - 1, order, p)]
    system.extend(reduce_expr(variable ** p - variable, order, p) for variable in variables)
    basis = S.groebner(system, *order, modulus=p, order="lex", method="f5b")
    polynomials = [item.as_expr() for item in basis.polys]
    triples = []
    evaluations = 0
    shape = True
    b0_roots, count = roots_from_basis(polynomials, b0, p, {})
    evaluations += count
    if b0_roots is None:
        shape, b0_roots = False, []
    for value_b0 in b0_roots:
        a2_roots, count = roots_from_basis(polynomials, a2, p, {b0: value_b0})
        evaluations += count
        if a2_roots is None:
            shape = False
            continue
        for value_a2 in a2_roots:
            a1_roots, count = roots_from_basis(
                polynomials, a1, p, {b0: value_b0, a2: value_a2}
            )
            evaluations += count
            if a1_roots is None:
                shape = False
                continue
            for value_a1 in a1_roots:
                triple = (value_a1, value_a2, value_b0)
                determinant = int(det_a.subs(dict(zip(variables, triple)))) % p
                if not determinant:
                    continue
                value_u = pow(determinant, -1, p)
                substitutions = {u: value_u, a1: value_a1, a2: value_a2, b0: value_b0}
                if all(int(expression.subs(substitutions)) % p == 0 for expression in system):
                    triples.append(triple)
    triples = sorted(set(triples))
    verified = []
    if not random_control:
        for triple in triples:
            matrix = evaluate_pencil(coefficients, triple, p)
            rank = matrix_rank(matrix, p)
            r, s = target
            a0 = (s * (r + triple[2]) - triple[0] * r - triple[1] * r * r) % p
            zero_ids = []
            for index, (x, y) in enumerate(base):
                value = (a0 + triple[0] * x + triple[1] * x * x + (x + triple[2]) * y) % p
                if value == 0:
                    zero_ids.append(index)
            accepted = (
                rank == len(matrix) - 4
                and len(zero_ids) == 4
                and len({base[index][0] for index in zero_ids}) == 4
                and GEOMETRY.point_sum(base, zero_ids, p, a) == target
            )
            verified.append({
                "parameters": list(triple),
                "rank": rank,
                "zero_ids": zero_ids,
                "accepted": accepted,
            })
    direct_parameters = []
    if not random_control:
        transformed = transform_pencil(curve_coefficients, p, chart)[0]
        for ids in GEOMETRY.generic_witnesses(base, target, p, a):
            triple = witness_parameters(base, ids, target, p)
            require(triple is not None, "direct witness outside affine chart")
            if numeric_chart_predicate(transformed, triple, p)[2]:
                direct_parameters.append(triple)
    direct_parameters = sorted(set(direct_parameters))
    accepted_parameters = sorted(
        tuple(row["parameters"]) for row in verified if row["accepted"]
    )
    ground_truth_equal = None if random_control else accepted_parameters == direct_parameters
    zero_dimensional = bool(basis.is_zero_dimensional)
    complete = zero_dimensional and shape and (random_control or ground_truth_equal)
    return {
        "schema": SCHEMA,
        "protocol_id": PROTOCOL,
        "kind": kind,
        "cell": {"p": p, "a": a, "b": b, "n": n, "arm": arm},
        "chart": chart,
        "target": list(target),
        "target_seed": target_seed,
        "planted_ids": planted,
        "input": {
            "curve_pencil_digest": curve_pencil_digest,
            "input_pencil_digest": digest_json(coefficients),
            "support_mask_digest": digest_json(input_support),
            "matched_support_pass": input_support == curve_support,
        },
        "construction": construction,
        "system": {
            "variables": len(order),
            "equations": len(system),
            "input_degrees": [S.Poly(value, *order, modulus=p).total_degree() for value in system],
            "input_terms": [len(S.Poly(value, *order, modulus=p).terms()) for value in system],
            "basis_size": len(basis.polys),
            "basis_degrees": [item.total_degree() for item in basis.polys],
            "basis_terms": [len(item.terms()) for item in basis.polys],
            "basis_digest": digest_json([str(value) for value in polynomials]),
            "zero_dimensional": zero_dimensional,
            "root_evaluations": evaluations,
            "shape": shape,
        },
        "triples": [list(row) for row in triples],
        "triple_digest": digest_json([list(row) for row in triples]),
        "verified": verified,
        "verification_digest": digest_json(verified),
        "ground_truth": {
            "direct_chart_parameters": [list(row) for row in direct_parameters],
            "accepted_equal_direct": ground_truth_equal,
        },
        "complete": complete,
        "decision": "CHART_SOLVE_COMPLETE" if complete else "CHART_SOLVE_INCOMPLETE",
    }


def selftest():
    for p, d in ((7, 6), (11, 8)):
        for chart in (0, CHARTS - 1):
            for side in ("left", "right"):
                require(matrix_rank(chart_preconditioner(p, d, chart, side), p) == d,
                        "preconditioner selftest")
    variables = S.symbols("x y z")
    matrix = [[variables[0] + 1, variables[1]], [variables[2], variables[0] - 2]]
    value, _ = bareiss_det(matrix, variables, 31)
    expected = reduce_expr(S.det(S.Matrix(matrix)), variables, 31)
    require(S.Poly(value - expected, *variables, modulus=31).is_zero, "Bareiss selftest")
    singular_chart_control()
    print("fraction-free Schur selftest: pass")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--selftest", action="store_true")
    parser.add_argument("--toy-controls", action="store_true")
    parser.add_argument("--curve-structure", action="store_true")
    parser.add_argument("--solve-chart", action="store_true")
    parser.add_argument("--random-control", action="store_true")
    parser.add_argument("--p", type=int)
    parser.add_argument("--n", type=int)
    parser.add_argument("--arm", choices=("fresh", "planted"))
    parser.add_argument("--chart", type=int)
    args = parser.parse_args()
    if args.selftest:
        selftest()
        return
    if args.toy_controls:
        print(json.dumps(toy_controls(), sort_keys=True, separators=(",", ":")))
        return
    if args.curve_structure:
        require(args.p is not None and args.n is not None and args.arm, "cell arguments")
        print(json.dumps(curve_structure(args.p, args.n, args.arm),
                         sort_keys=True, separators=(",", ":")))
        return
    if args.solve_chart:
        require(args.p is not None and args.n is not None and args.arm, "cell arguments")
        require(args.chart is not None and 0 <= args.chart < CHARTS, "chart argument")
        print(json.dumps(solve_chart(args.p, args.n, args.arm, args.chart, args.random_control),
                         sort_keys=True, separators=(",", ":")))
        return
    parser.error("select --selftest, --toy-controls, --curve-structure, or --solve-chart")


if __name__ == "__main__":
    main()
