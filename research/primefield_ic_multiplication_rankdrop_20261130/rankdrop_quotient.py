#!/usr/bin/env python3
"""Protocol 016 structured multiplication-pencil / quotient-lift producer."""

import argparse
import hashlib
import hmac
import importlib.util
import json
from pathlib import Path

import sympy as S

PROTOCOL = "PRIMEFIELD-IC-MULTIPLICATION-RANKDROP-QUOTIENT-016"
SCHEMA = "primefield-ic-multiplication-rankdrop/v2"
MASTER = bytes.fromhex("83e159d617d648d085428512f394e4cdb9a3d4287e9cda9ee5dc7f2dfb01209a")
ROOT = Path(__file__).resolve().parents[1]
FIXTURES = {31: (5, 10), 61: (6, 29), 101: (8, 15)}
MONOMIALS = (
    lambda a1, a2, b0: 1,
    lambda a1, a2, b0: a1,
    lambda a1, a2, b0: a2,
    lambda a1, a2, b0: b0,
    lambda a1, a2, b0: a1 * a1,
    lambda a1, a2, b0: a1 * a2,
    lambda a1, a2, b0: a1 * b0,
    lambda a1, a2, b0: a2 * a2,
    lambda a1, a2, b0: a2 * b0,
    lambda a1, a2, b0: b0 * b0,
)


class Failure(Exception):
    pass


def require(value, message):
    if not value:
        raise Failure(message)


def load_module(name, relative):
    path = ROOT / relative
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


GEOMETRY = load_module(
    "protocol004_geometry",
    "primefield_ic_elliptic_normal_secant_20261130/verify.py",
)


def poly_mul(left, right):
    out = [S.Integer(0)] * (len(left) + len(right) - 1)
    for i, u in enumerate(left):
        for j, v in enumerate(right):
            out[i + j] += u * v
    return [S.expand(value) for value in out]


def reduce_expr(value, variables, p):
    return S.Poly(S.expand(value), *variables, modulus=p).as_expr()


def norm_quartic_symbolic(p, a, b, target):
    a1, a2, b0 = S.symbols("a1 a2 b0")
    variables = (a1, a2, b0)
    r, s = target
    a0 = s * (r + b0) - a1 * r - a2 * r * r
    aa = poly_mul((a0, a1, a2), (a0, a1, a2)) + [S.Integer(0)]
    bb = poly_mul((b0, 1), (b0, 1))
    fbb = poly_mul((b, a, 0, 1), bb)
    negative_norm = [reduce_expr(-(aa[i] - fbb[i]), variables, p) for i in range(6)]
    q = [S.Integer(0)] * 5
    q[4] = S.Integer(1)
    for k in range(3, -1, -1):
        q[k] = reduce_expr(negative_norm[k + 1] + r * q[k + 1], variables, p)
    require(S.Poly(negative_norm[0] + r * q[0], *variables, modulus=p).is_zero,
            "target factor")
    return variables, tuple(q)


def dense_random_quartic(p, n, arm):
    coefficients = []
    for output in range(4):
        row = []
        for term in range(len(MONOMIALS)):
            message = (f"primefield-ic-multiplication-rankdrop/v1\0{p}/{n}/{arm}/"
                       f"dense_random_quartic/{output * len(MONOMIALS) + term}").encode()
            row.append(int.from_bytes(hmac.new(MASTER, message, hashlib.sha256).digest(), "big") % p)
        coefficients.append(row)
    return coefficients


def random_quartic_symbolic(p, coefficients):
    a1, a2, b0 = S.symbols("a1 a2 b0")
    variables = (a1, a2, b0)
    values = [fn(a1, a2, b0) for fn in MONOMIALS]
    q = []
    for row in coefficients:
        q.append(reduce_expr(sum(c * value for c, value in zip(row, values)), variables, p))
    return variables, tuple(q + [S.Integer(1)])


def quotient_lift_equations(p, n, variables, q):
    degree = n - 4
    require(degree >= 1, "n must be at least five")
    hvars = S.symbols(" ".join(f"h{i}" for i in range(degree)))
    if degree == 1 and not isinstance(hvars, tuple):
        hvars = (hvars,)
    h = tuple(hvars) + (S.Integer(1),)
    product = poly_mul(q, h)
    all_variables = tuple(hvars) + tuple(variables)
    equations = []
    for i, value in enumerate(product):
        target = -1 if i == 0 else 1 if i == n else 0
        equations.append(reduce_expr(value - target, all_variables, p))
    return tuple(hvars), tuple(equations)


def roots_from_basis(polys, variable, p, substitutions):
    usable = []
    for expression in polys:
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


def poly_div_xn(q, n, p):
    work = [0] * (n + 1)
    work[0], work[n] = -1 % p, 1
    quotient = [0] * (n - 3)
    for degree in range(n, 3, -1):
        leading = work[degree] % p
        quotient[degree - 4] = leading
        for j in range(5):
            work[degree - 4 + j] = (work[degree - 4 + j] - leading * q[j]) % p
    return quotient, [value % p for value in work[:4]]


def evaluate_q(q, variables, triple, p):
    substitutions = dict(zip(variables, triple))
    return [int(expression.subs(substitutions)) % p for expression in q]


def quotient_solver(p, a, b, n, target, random_coefficients=None):
    if random_coefficients is None:
        variables, q = norm_quartic_symbolic(p, a, b, target)
        kind = "curve"
    else:
        variables, q = random_quartic_symbolic(p, random_coefficients)
        kind = "dense_random"
    hvars, equations = quotient_lift_equations(p, n, variables, q)
    order = hvars + variables
    basis = S.groebner(equations, *order, modulus=p, order="lex", method="f5b")
    polynomials = [item.as_expr() for item in basis.polys]
    a1, a2, b0 = variables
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
                polynomials, a1, p, {b0: value_b0, a2: value_a2})
            evaluations += count
            if a1_roots is None:
                shape = False
                continue
            for value_a1 in a1_roots:
                triple = (value_a1, value_a2, value_b0)
                q_numeric = evaluate_q(q, variables, triple, p)
                quotient, remainder = poly_div_xn(q_numeric, n, p)
                if not any(remainder):
                    triples.append((triple, q_numeric, quotient))
    return {
        "kind": kind,
        "shape": shape,
        "variables": len(order),
        "equations": len(equations),
        "input_degrees": [S.Poly(f, *order, modulus=p).total_degree() for f in equations],
        "input_terms": [len(S.Poly(f, *order, modulus=p).terms()) for f in equations],
        "basis_size": len(basis.polys),
        "basis_degrees": [item.total_degree() for item in basis.polys],
        "basis_terms": [len(item.terms()) for item in basis.polys],
        "root_evaluations": evaluations,
        "triples": [
            {"parameters": list(triple), "q": q_numeric, "h": quotient}
            for triple, q_numeric, quotient in sorted(triples)
        ],
    }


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
    matrix = [[0] * degree for _ in range(degree)]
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
    poly_bf = [int(value) % p for value in poly_mul(poly_b, [b, a, 0, 1])]
    modulus = factor_base_modulus(valid_x, p)
    degree = len(valid_x)
    ma = multiplication_block(poly_a, modulus, p)
    mb = multiplication_block(poly_b, modulus, p)
    mbf = multiplication_block(poly_bf, modulus, p)
    matrix = []
    for row in range(degree):
        matrix.append(ma[row] + mbf[row])
    for row in range(degree):
        matrix.append(mb[row] + ma[row])
    return matrix, (a0, a1, a2, b0), modulus


def matrix_rank(matrix, p):
    work = [[value % p for value in row] for row in matrix]
    row = 0
    additions = multiplications = inversions = 0
    for column in range(len(work[0])):
        pivot = next((i for i in range(row, len(work)) if work[i][column]), None)
        if pivot is None:
            continue
        work[row], work[pivot] = work[pivot], work[row]
        inverse = pow(work[row][column], -1, p)
        inversions += 1
        for j in range(column, len(work[row])):
            work[row][j] = work[row][j] * inverse % p
            multiplications += 1
        for i in range(len(work)):
            if i == row or not work[i][column]:
                continue
            factor = work[i][column]
            for j in range(column, len(work[i])):
                work[i][j] = (work[i][j] - factor * work[row][j]) % p
                additions += 1
                multiplications += 1
        row += 1
        if row == len(work):
            break
    return row, {"additions": additions, "multiplications": multiplications, "inversions": inversions}


def section_value(point, coefficients, p):
    x, y = point
    a0, a1, a2, b0 = coefficients
    return (a0 + a1 * x + a2 * x * x + (x + b0) * y) % p


def block_rank_sum(p, a, b, valid_x, target, triple):
    a1, a2, b0 = triple
    r, s = target
    a0 = (s * (r + b0) - a1 * r - a2 * r * r) % p
    total_nullity = 0
    blocks = 0
    for x in valid_x:
        av = (a0 + a1 * x + a2 * x * x) % p
        bv = (b0 + x) % p
        fv = (x**3 + a * x + b) % p
        rank, _ = matrix_rank([[av, bv * fv % p], [bv, av]], p)
        total_nullity += 2 - rank
        blocks += 1
    return blocks, total_nullity


def section_receipt(p, a, b, valid_x, target, base, triple):
    matrix, coefficients, modulus = multiplication_matrix(p, a, b, valid_x, target, triple)
    rank, operations = matrix_rank(matrix, p)
    zero_ids = [i for i, point in enumerate(base) if section_value(point, coefficients, p) == 0]
    blocks, block_nullity = block_rank_sum(p, a, b, valid_x, target, triple)
    require(len(matrix) - rank == len(zero_ids) == block_nullity, "nullity bridge")
    return {
        "parameters": list(triple),
        "coefficients": list(coefficients),
        "factor_base_modulus": modulus,
        "matrix": matrix,
        "matrix_dimension": len(matrix),
        "matrix_nonzeros": sum(value != 0 for row in matrix for value in row),
        "rank": rank,
        "nullity": len(matrix) - rank,
        "zero_ids": zero_ids,
        "dft_blocks": blocks,
        "dft_block_nullity": block_nullity,
        "rank_operations": operations,
    }


def stream_value(p, n, arm, stream, index):
    message = f"primefield-ic-multiplication-rankdrop/v1\0{p}/{n}/{arm}/{stream}/{index}".encode()
    return int.from_bytes(hmac.new(MASTER, message, hashlib.sha256).digest(), "big") % p


def random_section_receipts(p, a, b, n, arm, target, base, valid_x):
    rows = []
    for index in range(32):
        triple = tuple(stream_value(p, n, arm, "random_projective_section", 3 * index + j)
                       for j in range(3))
        rows.append(section_receipt(p, a, b, valid_x, target, base, triple))
    return rows


def witness_hash(rows):
    return GEOMETRY.solution_hash(rows)


def curve_certificates(p, a, b, n, target, base, valid_x, solver):
    found = {}
    receipts = []
    for item in solver["triples"]:
        triple = tuple(item["parameters"])
        receipt = section_receipt(p, a, b, valid_x, target, base, triple)
        ids = receipt["zero_ids"]
        if len(ids) == 4 and len({base[i][0] for i in ids}) == 4:
            key = tuple(sorted(ids))
            if GEOMETRY.point_sum(base, key, p, a) == target:
                found[key] = {
                    "ids": list(key), "parameters": list(triple), "q": item["q"],
                    "h": item["h"], "matrix": receipt,
                }
        receipts.append(receipt)
    rows = sorted(found)
    return [found[key] for key in rows], receipts, rows


def solve_cell(p, n, arm, include_random_solver=True):
    require(p in FIXTURES and n in (5, 10) and arm in ("fresh", "planted"), "cell")
    a, b = FIXTURES[p]
    base, valid_x = GEOMETRY.factor_base(p, a, b, n)
    require(len(valid_x) >= 4 and len(base) == 2 * len(valid_x), "separable factor base")
    require(all(len({point[1] for point in base if point[0] == x}) == 2 for x in valid_x),
            "separable fibers")
    target, planted, target_seed = GEOMETRY.derive_target(p, a, b, n, arm, base)
    solver = quotient_solver(p, a, b, n, target)
    certificates, section_receipts, rows = curve_certificates(
        p, a, b, n, target, base, valid_x, solver)
    generic = GEOMETRY.generic_witnesses(base, target, p, a)
    random_coefficients = dense_random_quartic(p, n, arm)
    random_solver = (quotient_solver(p, a, b, n, target, random_coefficients)
                     if include_random_solver else None)
    random_sections = random_section_receipts(p, a, b, n, arm, target, base, valid_x)
    return {
        "schema": SCHEMA,
        "protocol_id": PROTOCOL,
        "cell": {"p": p, "a": a, "b": b, "n": n, "arm": arm},
        "base_points": len(base),
        "base_x": len(valid_x),
        "target": list(target),
        "target_seed": target_seed,
        "planted_ids": planted,
        "candidate": solver,
        "candidate_sections": section_receipts,
        "certificates": certificates,
        "candidate_witness_count": len(rows),
        "candidate_witness_hash": witness_hash(rows),
        "generic_witness_count": len(generic),
        "generic_witness_hash": witness_hash(generic),
        "exact_match": rows == generic,
        "random_projective_sections": random_sections,
        "random_nullity_bridge_pass": all(
            row["nullity"] == len(row["zero_ids"]) == row["dft_block_nullity"]
            for row in random_sections
        ),
        "dense_random_quartic_coefficients": random_coefficients,
        "dense_random_solver": random_solver,
        "bindings": {
            "protocol006_source_sha256": hashlib.sha256(
                (ROOT / "primefield_ic_elliptic_normal_remainder_ideal_20261130/remainder_solver.py").read_bytes()
            ).hexdigest(),
            "protocol015_result_sha256": "e2657f261895fae04fc854b02fd16fdb995e0f5c51fc77e0f09ab26a07e54208",
            "protocol015_direct_charged_field_operations": 504122,
        },
    }


def selftest():
    p, a, b, n, target = 31, 5, 10, 5, (5, 6)
    variables, q = norm_quartic_symbolic(p, a, b, target)
    hvars, equations = quotient_lift_equations(p, n, variables, q)
    require(len(hvars) == 1 and len(equations) == n + 1, "lift dimensions")
    base, valid_x = GEOMETRY.factor_base(p, a, b, n)
    require(len(base) == 2 * n and len(valid_x) == n, "selftest base")
    for triple in ((0, 0, 0), (1, 2, 3), (30, 4, 9)):
        receipt = section_receipt(p, a, b, valid_x, target, base, triple)
        require(receipt["nullity"] == len(receipt["zero_ids"]), "selftest nullity")
    print("rankdrop quotient selftest: pass")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--selftest", action="store_true")
    parser.add_argument("--p", type=int)
    parser.add_argument("--n", type=int)
    parser.add_argument("--arm", choices=("fresh", "planted"))
    parser.add_argument("--skip-random-solver", action="store_true")
    args = parser.parse_args()
    if args.selftest:
        selftest()
        return
    if args.p is None or args.n is None or args.arm is None:
        parser.error("--p, --n, and --arm are required")
    result = solve_cell(args.p, args.n, args.arm, not args.skip_random_solver)
    print(json.dumps(result, sort_keys=True, separators=(",", ":")))


if __name__ == "__main__":
    main()
