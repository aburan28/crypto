#!/usr/bin/env python3
"""Independent SymPy verifier for the frozen Protocol 018 chart-0 gate."""

import argparse
import copy
import hashlib
import importlib.util
import json
from pathlib import Path

import sympy as S

VERIFY_PATH = Path(__file__).with_name("verify_curve_structure.py")
VERIFY_SPEC = importlib.util.spec_from_file_location("independent_curve_structure", VERIFY_PATH)
V = importlib.util.module_from_spec(VERIFY_SPEC)
VERIFY_SPEC.loader.exec_module(V)


PROTOCOL = "PRIMEFIELD-IC-FRACTION-FREE-SCHUR-018"
SCHEMA = "primefield-ic-fraction-free-schur/v1"


def require(value, message):
    if not value:
        raise ValueError(message)


def digest_json(value):
    encoded = json.dumps(value, sort_keys=True, separators=(",", ":")).encode()
    return hashlib.sha256(encoded).hexdigest()


def support_mask(coefficients):
    return [[[bool(value) for value in row] for row in matrix]
            for matrix in coefficients]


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
                    work[i][j] = S.Poly(
                        numerator, *variables, modulus=p
                    ).exquo(S.Poly(previous, *variables, modulus=p)).as_expr()
                    work_count["exact_divisions"] += 1
                else:
                    work[i][j] = numerator
                work_count["max_live_terms"] = max(
                    work_count["max_live_terms"],
                    poly_terms(work[i][j], variables, p),
                )
        previous = pivot
    return reduce_expr(sign * work[-1][-1], variables, p), work_count


def bordered(matrix, r, out_row, out_column):
    rows = list(range(r)) + [r + out_row]
    columns = list(range(r)) + [r + out_column]
    return [[matrix[i][j] for j in columns] for i in rows]


def symbolic_chart(coefficients, p, chart):
    transformed = V.transform(coefficients, p, chart)
    left = V.chart_matrix(p, len(coefficients[0]), chart, "left")
    right = V.chart_matrix(p, len(coefficients[0]), chart, "right")
    a1, a2, b0 = S.symbols("a1 a2 b0")
    variables = (a1, a2, b0)
    weights = (1,) + variables
    d = len(transformed[0])
    matrix = [[sum(weights[k] * transformed[k][i][j] for k in range(4))
               for j in range(d)] for i in range(d)]
    r = d - 4
    pivot = [row[:r] for row in matrix[:r]]
    block_b = [row[r:] for row in matrix[:r]]
    block_c = [row[:r] for row in matrix[r:]]
    block_d = [row[r:] for row in matrix[r:]]
    det_a, block_work = bareiss_det(pivot, variables, p)
    adjugate = V.zeros(r, r)
    for i in range(r):
        for j in range(r):
            minor = [[pivot[row][column] for column in range(r) if column != i]
                     for row in range(r) if row != j]
            value, item_work = bareiss_det(minor, variables, p)
            merge_work(block_work, item_work)
            adjugate[i][j] = reduce_expr(
                (-1 if (i + j) % 2 else 1) * value, variables, p
            )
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
    require(all(S.Poly(schur[i][j] - bordered_values[i][j], *variables,
                       modulus=p).is_zero for i in range(4) for j in range(4)),
            "dual construction mismatch")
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
        "identity_pass": True,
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
    roots = [value for value in range(p)
             if all(int(expression.subs(variable, value)) % p == 0
                    for expression in usable)]
    return roots, p * len(usable)


def build_expected(random_control):
    p, n, arm, chart = 31, 5, "fresh", 0
    coefficients, a, b, target, planted, target_seed, base, _valid_x = V.curve_pencil(
        p, n, arm
    )
    curve_coefficients = coefficients
    curve_pencil_digest = digest_json(curve_coefficients)
    curve_support = support_mask(curve_coefficients)
    kind = "random_control" if random_control else "candidate"
    if random_control:
        coefficients = V.matched_random_pencil(coefficients, p, n, arm)
    input_support = support_mask(coefficients)
    require(input_support == curve_support, "support mismatch")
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
                substitutions = {
                    u: pow(determinant, -1, p),
                    a1: value_a1,
                    a2: value_a2,
                    b0: value_b0,
                }
                if all(int(expression.subs(substitutions)) % p == 0 for expression in system):
                    triples.append(triple)
    triples = sorted(set(triples))
    verified = []
    if not random_control:
        for triple in triples:
            matrix = V.evaluate(coefficients, triple, p)
            matrix_rank = V.rank(matrix, p)
            target_x, target_y = target
            a0 = (target_y * (target_x + triple[2]) - triple[0] * target_x
                  - triple[1] * target_x * target_x) % p
            zero_ids = []
            for index, (x, y) in enumerate(base):
                value = (a0 + triple[0] * x + triple[1] * x * x
                         + (x + triple[2]) * y) % p
                if value == 0:
                    zero_ids.append(index)
            accepted = (matrix_rank == len(matrix) - 4 and len(zero_ids) == 4
                        and len({base[index][0] for index in zero_ids}) == 4
                        and V.point_sum(base, zero_ids, p, a) == target)
            verified.append({
                "parameters": list(triple),
                "rank": matrix_rank,
                "zero_ids": zero_ids,
                "accepted": accepted,
            })
    direct_parameters = []
    if not random_control:
        transformed = V.transform(curve_coefficients, p, chart)
        for ids in V.generic_witnesses(base, target, p, a):
            triple = V.witness_parameters(base, ids, target, p)
            require(triple is not None, "direct witness outside affine chart")
            if V.chart_predicate(transformed, triple, p)[1]:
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
            "input_degrees": [S.Poly(value, *order, modulus=p).total_degree()
                              for value in system],
            "input_terms": [len(S.Poly(value, *order, modulus=p).terms())
                            for value in system],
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


def verify_document(document, expected=None):
    require(document.get("schema") == SCHEMA and document.get("protocol_id") == PROTOCOL,
            "identity")
    require(document.get("kind") in ("candidate", "random_control"), "kind")
    require(document.get("cell") == {"p": 31, "a": 5, "b": 10,
                                     "n": 5, "arm": "fresh"}, "cell")
    require(document.get("chart") == 0, "chart")
    if expected is None:
        expected = build_expected(document["kind"] == "random_control")
    require(document == expected, "canonical chart receipt mismatch")
    return expected


def set_path(document, path, value):
    target = document
    for component in path[:-1]:
        target = target[component]
    target[path[-1]] = value


def mutation_receipt(document, expected):
    mutations = [
        ("chart_index", ["chart"], 1),
        ("target", ["target", 0], (document["target"][0] + 1) % 31),
        ("input_pencil", ["input", "input_pencil_digest"], "0" * 64),
        ("random_support", ["input", "support_mask_digest"], "0" * 64),
        ("determinant", ["construction", "determinant_digest"], "0" * 64),
        ("schur_numerator", ["construction", "equation_digest"], "0" * 64),
        ("bordered_numerator", ["construction", "bordered_digest"], "0" * 64),
        ("operation_count", ["construction", "schur_work", "polynomial_additions"],
         document["construction"]["schur_work"]["polynomial_additions"] + 1),
        ("basis", ["system", "basis_digest"], "0" * 64),
        ("recovered_triple", ["triples"],
         ([[0, 0, 0]] if not document["triples"] else
          [[(document["triples"][0][0] + 1) % 31] + document["triples"][0][1:]]
          + document["triples"][1:])),
        ("verification_digest", ["verification_digest"], "0" * 64),
        ("decision", ["decision"], "MUTATED"),
    ]
    if document["verified"] and document["verified"][0]["zero_ids"]:
        mutations.append((
            "witness_id", ["verified", 0, "zero_ids", 0],
            document["verified"][0]["zero_ids"][0] + 1,
        ))
    results = []
    for name, path, value in mutations:
        changed = copy.deepcopy(document)
        set_path(changed, path, value)
        rejected = False
        try:
            verify_document(changed, expected)
        except (KeyError, TypeError, ValueError):
            rejected = True
        require(rejected, name + " mutation accepted")
        results.append({"mutation": name, "rejected": True})
    return results


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("receipt")
    parser.add_argument("--mutations", action="store_true")
    args = parser.parse_args()
    with open(args.receipt, "r", encoding="utf-8") as handle:
        document = json.load(handle)
    expected = verify_document(document)
    output = {
        "schema": "primefield-ic-fraction-free-schur-chart-verification/v1",
        "protocol_id": PROTOCOL,
        "kind": document["kind"],
        "status": "PASS",
    }
    if args.mutations:
        output["mutations"] = mutation_receipt(document, expected)
    print(json.dumps(output, sort_keys=True, separators=(",", ":")))


if __name__ == "__main__":
    main()
