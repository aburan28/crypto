#!/usr/bin/env python3
"""Independent standard-library verifier for Protocol 018 curve structure."""

import argparse
import copy
import hashlib
import hmac
import itertools
import json
import struct


PROTOCOL = "PRIMEFIELD-IC-FRACTION-FREE-SCHUR-018"
SCHEMA = "primefield-ic-fraction-free-schur/v1"
SCHUR_MASTER = bytes.fromhex(
    "275c961d3a8402e44bfcec2dab92329f97366320798f022258b0f39aaa8e84dd"
)
GEOMETRY_MASTER = bytes.fromhex(
    "cdc27cba94a574af70eeaf4effdb2dab1efccf9eef907db1159fd7806bbf85cc"
)
FIXTURES = {31: (5, 10), 61: (6, 29), 101: (8, 15)}
CHARTS = 16
MASK = (1 << 64) - 1
INF = None


def require(value, message):
    if not value:
        raise ValueError(message)


def digest_json(value):
    encoded = json.dumps(value, sort_keys=True, separators=(",", ":")).encode()
    return hashlib.sha256(encoded).hexdigest()


def child_seed(domain, p, n, arm):
    material = (domain.encode() + b"\0" + GEOMETRY_MASTER
                + struct.pack(">QQ", p, n) + arm.encode())
    return int.from_bytes(hashlib.sha256(material).digest()[:8], "big")


class SplitMix64:
    def __init__(self, seed):
        self.state = seed

    def next(self):
        self.state = (self.state + 0x9E3779B97F4A7C15) & MASK
        value = self.state
        value = ((value ^ (value >> 30)) * 0xBF58476D1CE4E5B9) & MASK
        value = ((value ^ (value >> 27)) * 0x94D049BB133111EB) & MASK
        return value ^ (value >> 31)


def curve_rhs(x, p, a, b):
    return (x * x * x + a * x + b) % p


def point_add(left, right, p, a):
    if left is INF:
        return right
    if right is INF:
        return left
    x1, y1 = left
    x2, y2 = right
    if x1 == x2 and (y1 + y2) % p == 0:
        return INF
    if left == right:
        if y1 == 0:
            return INF
        slope = (3 * x1 * x1 + a) * pow(2 * y1, -1, p) % p
    else:
        slope = (y2 - y1) * pow(x2 - x1, -1, p) % p
    x3 = (slope * slope - x1 - x2) % p
    return x3, (slope * (x1 - x3) - y1) % p


def point_sum(points, ids, p, a):
    total = INF
    for index in ids:
        total = point_add(total, points[index], p, a)
    return total


def factor_base(p, a, b, n):
    points = []
    valid_x = []
    for x in range(1, p):
        if pow(x, n, p) != 1:
            continue
        ys = [y for y in range(p) if y * y % p == curve_rhs(x, p, a, b)]
        if ys:
            valid_x.append(x)
            points.extend((x, y) for y in ys)
    return sorted(points), valid_x


def derive_target(p, a, b, n, arm, base):
    seed = child_seed("elliptic-normal-section/target/v1", p, n, arm)
    stream = SplitMix64(seed)
    if arm == "fresh":
        for _ in range(1_000_000):
            x = stream.next() % p
            if x and pow(x, n, p) == 1:
                continue
            ys = [y for y in range(p) if y * y % p == curve_rhs(x, p, a, b)]
            if not ys:
                continue
            y = ys[0]
            if y and stream.next() & 1:
                y = (-y) % p
            return (x, y), [], seed
    elif arm == "planted":
        for _ in range(1_000_000):
            ids = []
            xs = set()
            while len(ids) < 4:
                index = stream.next() % len(base)
                if base[index][0] not in xs:
                    ids.append(index)
                    xs.add(base[index][0])
            target = point_sum(base, ids, p, a)
            if target is INF or (target[0] and pow(target[0], n, p) == 1):
                continue
            return target, sorted(ids), seed
    raise ValueError("target derivation exhausted")


def generic_witnesses(base, target, p, a):
    pairs = {}
    for i, j in itertools.combinations(range(len(base)), 2):
        if base[i][0] != base[j][0]:
            value = point_add(base[i], base[j], p, a)
            pairs.setdefault(value, []).append((i, j))
    found = set()
    for value, lefts in pairs.items():
        negative = INF if value is INF else (value[0], (-value[1]) % p)
        required = point_add(target, negative, p, a)
        for i, j in lefts:
            for k, ell in pairs.get(required, []):
                ids = tuple(sorted((i, j, k, ell)))
                if len({base[index][0] for index in ids}) == 4:
                    found.add(ids)
    return sorted(found)


def solution_hash(rows):
    encoded = sorted(set(",".join(map(str, sorted(row))) + "," for row in rows))
    return hashlib.sha256("".join(row + "\n" for row in encoded).encode()).hexdigest()


def zeros(rows, columns):
    return [[0 for _ in range(columns)] for _ in range(rows)]


def identity(size):
    result = zeros(size, size)
    for i in range(size):
        result[i][i] = 1
    return result


def matmul(left, right, p):
    require(left and right and len(left[0]) == len(right), "matrix dimensions")
    result = zeros(len(left), len(right[0]))
    for i in range(len(left)):
        for k in range(len(right)):
            for j in range(len(right[0])):
                result[i][j] = (result[i][j] + left[i][k] * right[k][j]) % p
    return result


def rank(matrix, p):
    work = [[value % p for value in row] for row in matrix]
    next_row = 0
    for column in range(len(work[0])):
        pivot = next((i for i in range(next_row, len(work)) if work[i][column]), None)
        if pivot is None:
            continue
        work[next_row], work[pivot] = work[pivot], work[next_row]
        inverse = pow(work[next_row][column], -1, p)
        work[next_row] = [value * inverse % p for value in work[next_row]]
        for i in range(len(work)):
            if i != next_row and work[i][column]:
                scale = work[i][column]
                work[i] = [(x - scale * y) % p
                           for x, y in zip(work[i], work[next_row])]
        next_row += 1
        if next_row == len(work):
            break
    return next_row


def determinant(matrix, p):
    if not matrix:
        return 1
    work = [[value % p for value in row] for row in matrix]
    result = 1
    for column in range(len(work)):
        pivot = next((i for i in range(column, len(work)) if work[i][column]), None)
        if pivot is None:
            return 0
        if pivot != column:
            work[column], work[pivot] = work[pivot], work[column]
            result = -result
        pivot_value = work[column][column]
        result = result * pivot_value % p
        inverse = pow(pivot_value, -1, p)
        for i in range(column + 1, len(work)):
            scale = work[i][column] * inverse % p
            for j in range(column + 1, len(work)):
                work[i][j] = (work[i][j] - scale * work[column][j]) % p
    return result % p


def schur_word(message):
    return int.from_bytes(hmac.new(SCHUR_MASTER, message.encode(), hashlib.sha256).digest(),
                          "big")


def chart_matrix(p, d, chart, side):
    permutation = list(range(d))
    entry = 0
    for end in range(d - 1, 0, -1):
        message = (f"primefield-ic-fraction-free-schur/chart/v1\0"
                   f"{p}/{d}/{chart}/{side}/permutation/{entry}")
        choice = schur_word(message) % (end + 1)
        permutation[end], permutation[choice] = permutation[choice], permutation[end]
        entry += 1
    pi = zeros(d, d)
    lower = identity(d)
    upper = identity(d)
    for row, column in enumerate(permutation):
        pi[row][column] = 1
    for row in range(d):
        for column in range(row):
            message = (f"primefield-ic-fraction-free-schur/chart/v1\0"
                       f"{p}/{d}/{chart}/{side}/lower/{row * d + column}")
            lower[row][column] = schur_word(message) % p
        for column in range(row + 1, d):
            message = (f"primefield-ic-fraction-free-schur/chart/v1\0"
                       f"{p}/{d}/{chart}/{side}/upper/{row * d + column}")
            upper[row][column] = schur_word(message) % p
    result = matmul(matmul(pi, lower, p), upper, p)
    require(rank(result, p) == d, "singular preconditioner")
    return result


def polynomial_multiply(left, right, p):
    result = [0] * (len(left) + len(right) - 1)
    for i, x in enumerate(left):
        for j, y in enumerate(right):
            result[i + j] = (result[i + j] + x * y) % p
    return result


def factor_base_modulus(valid_x, p):
    modulus = [1]
    for x in valid_x:
        result = [0] * (len(modulus) + 1)
        for i, value in enumerate(modulus):
            result[i] = (result[i] - x * value) % p
            result[i + 1] = (result[i + 1] + value) % p
        modulus = result
    return modulus


def reduce_modulus(values, modulus, p):
    degree = len(modulus) - 1
    work = [value % p for value in values]
    while len(work) > degree:
        leading = work[-1]
        shift = len(work) - len(modulus)
        if leading:
            for j, value in enumerate(modulus):
                work[shift + j] = (work[shift + j] - leading * value) % p
        work.pop()
    return work + [0] * (degree - len(work))


def multiplication_block(values, modulus, p):
    degree = len(modulus) - 1
    result = zeros(degree, degree)
    for column in range(degree):
        image = reduce_modulus([0] * column + list(values), modulus, p)
        for row, value in enumerate(image):
            result[row][column] = value
    return result


def multiplication_matrix(p, a, b, valid_x, target, triple):
    a1, a2, b0 = triple
    target_x, target_y = target
    a0 = (target_y * (target_x + b0) - a1 * target_x
          - a2 * target_x * target_x) % p
    poly_a = [a0, a1, a2]
    poly_b = [b0, 1]
    poly_bf = polynomial_multiply(poly_b, [b, a, 0, 1], p)
    modulus = factor_base_modulus(valid_x, p)
    ma = multiplication_block(poly_a, modulus, p)
    mb = multiplication_block(poly_b, modulus, p)
    mbf = multiplication_block(poly_bf, modulus, p)
    return [ma[row] + mbf[row] for row in range(len(valid_x))] + [
        mb[row] + ma[row] for row in range(len(valid_x))
    ]


def curve_pencil(p, n, arm):
    require(p in FIXTURES and n in (5, 10) and arm in ("fresh", "planted"), "cell")
    a, b = FIXTURES[p]
    base, valid_x = factor_base(p, a, b, n)
    target, planted, target_seed = derive_target(p, a, b, n, arm, base)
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
    next_row = 0
    for column in range(3):
        pivot = next((i for i in range(next_row, len(work)) if work[i][column]), None)
        if pivot is None:
            continue
        work[next_row], work[pivot] = work[pivot], work[next_row]
        inverse = pow(work[next_row][column], -1, p)
        work[next_row] = [value * inverse % p for value in work[next_row]]
        for i in range(len(work)):
            if i != next_row and work[i][column]:
                scale = work[i][column]
                work[i] = [(x - scale * y) % p
                           for x, y in zip(work[i], work[next_row])]
        pivots.append(column)
        next_row += 1
    if len(pivots) != 3 or any(not any(row[:3]) and row[3] for row in work):
        return None
    result = [0, 0, 0]
    for i, column in enumerate(pivots):
        result[column] = work[i][3]
    if any((sum(x * y for x, y in zip(row[:3], result)) - row[3]) % p
           for row in work):
        return None
    return tuple(result)


def witness_parameters(base, ids, target, p):
    target_x, target_y = target
    rows = []
    rhs = []
    for index in ids:
        x, y = base[index]
        rows.append(((x - target_x) % p,
                     (x * x - target_x * target_x) % p,
                     (target_y + y) % p))
        rhs.append(-(target_y * target_x + x * y) % p)
    return solve_affine(rows, rhs, p)


def evaluate(coefficients, triple, p):
    weights = (1,) + tuple(triple)
    d = len(coefficients[0])
    return [[sum(weights[k] * coefficients[k][i][j] for k in range(4)) % p
             for j in range(d)] for i in range(d)]


def transform(coefficients, p, chart):
    d = len(coefficients[0])
    left = chart_matrix(p, d, chart, "left")
    right = chart_matrix(p, d, chart, "right")
    return [matmul(matmul(left, matrix, p), right, p) for matrix in coefficients]


def bordered(matrix, r, out_row, out_column):
    rows = list(range(r)) + [r + out_row]
    columns = list(range(r)) + [r + out_column]
    return [[matrix[i][j] for j in columns] for i in rows]


def chart_predicate(transformed, triple, p):
    matrix = evaluate(transformed, triple, p)
    r = len(matrix) - 4
    pivot = determinant([row[:r] for row in matrix[:r]], p)
    numerators = [determinant(bordered(matrix, r, i, j), p)
                  for i in range(4) for j in range(4)]
    return pivot, pivot != 0 and not any(numerators)


def random_nonzero(p, n, arm, coefficient, row, column):
    retry = 0
    while True:
        message = (f"primefield-ic-fraction-free-schur/random-pencil/v1\0"
                   f"{p}/{n}/{arm}/{coefficient}/{row}/{column}/retry/{retry}")
        value = schur_word(message) % p
        if value:
            return value
        retry += 1


def matched_random_pencil(coefficients, p, n, arm):
    return [[[random_nonzero(p, n, arm, k, i, j) if value else 0
              for j, value in enumerate(row)]
             for i, row in enumerate(matrix)]
            for k, matrix in enumerate(coefficients)]


def reconstruct_document(p, n, arm):
    coefficients, a, b, target, planted, target_seed, base, valid_x = curve_pencil(
        p, n, arm
    )
    d = len(coefficients[0])
    declared_rank = d - 4
    charts = [transform(coefficients, p, chart) for chart in range(CHARTS)]
    witnesses = []
    direct = generic_witnesses(base, target, p, a)
    for ids in direct:
        triple = witness_parameters(base, ids, target, p)
        require(triple is not None, "witness outside affine chart")
        matrix_rank = rank(evaluate(coefficients, triple, p), p)
        covered = []
        determinants = []
        for chart, transformed in enumerate(charts):
            pivot, accepted = chart_predicate(transformed, triple, p)
            determinants.append(pivot)
            if accepted:
                covered.append(chart)
        witnesses.append({
            "ids": list(ids),
            "parameters": list(triple),
            "rank": matrix_rank,
            "nullity": d - matrix_rank,
            "covered_charts": covered,
            "pivot_determinants": determinants,
        })
    exact_rank = all(row["rank"] == declared_rank for row in witnesses)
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
        "declared_rank": declared_rank,
        "pencil_digest": digest_json(coefficients),
        "random_pencil_digest": digest_json(random_coefficients),
        "witnesses": witnesses,
        "witness_hash": solution_hash(direct),
        "exact_rank_pass": exact_rank,
        "coverage_pass": coverage,
        "decision": "STRUCTURE_PASS" if exact_rank and coverage else "STRUCTURE_INVALID",
    }


def verify_document(document, expected=None):
    require(document.get("schema") == SCHEMA, "schema")
    require(document.get("protocol_id") == PROTOCOL, "protocol")
    require(document.get("kind") == "curve_structure", "kind")
    cell = document.get("cell", {})
    frozen = {"p": 31, "a": 5, "b": 10, "n": 5, "arm": "fresh"}
    require(cell == frozen, "frozen development cell")
    if expected is None:
        expected = reconstruct_document(31, 5, "fresh")
    require(document == expected, "canonical curve-structure receipt mismatch")
    return expected


def set_path(document, path, value):
    target = document
    for component in path[:-1]:
        target = target[component]
    target[path[-1]] = value


def mutation_receipt(document, expected):
    require(document["witnesses"] and document["witnesses"][0]["covered_charts"],
            "witness mutation precondition")
    first = document["witnesses"][0]
    p = document["cell"]["p"]
    mutations = [
        ("protocol_id", ["protocol_id"], PROTOCOL + "-mutated"),
        ("cell_curve", ["cell", "a"], document["cell"]["a"] + 1),
        ("target", ["target", 0], (document["target"][0] + 1) % p),
        ("target_seed", ["target_seed"], document["target_seed"] + 1),
        ("affine_pencil_digest", ["pencil_digest"], "0" * 64),
        ("random_support_pencil_digest", ["random_pencil_digest"], "0" * 64),
        ("witness_id", ["witnesses", 0, "ids", 0], first["ids"][0] + 1),
        ("recovered_parameter", ["witnesses", 0, "parameters", 0],
         (first["parameters"][0] + 1) % p),
        ("exact_rank", ["witnesses", 0, "rank"], first["rank"] + 1),
        ("pivot_determinant", ["witnesses", 0, "pivot_determinants", 0],
         (first["pivot_determinants"][0] + 1) % p),
        ("covered_chart", ["witnesses", 0, "covered_charts", 0],
         (first["covered_charts"][0] + 1) % CHARTS),
        ("witness_hash", ["witness_hash"], "0" * 64),
        ("decision", ["decision"], "STRUCTURE_INVALID"),
    ]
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
        "schema": "primefield-ic-fraction-free-schur-curve-verification/v1",
        "protocol_id": PROTOCOL,
        "status": "PASS",
    }
    if args.mutations:
        output["mutations"] = mutation_receipt(document, expected)
    print(json.dumps(output, sort_keys=True, separators=(",", ":")))


if __name__ == "__main__":
    main()
