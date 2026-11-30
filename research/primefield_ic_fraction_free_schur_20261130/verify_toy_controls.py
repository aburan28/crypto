#!/usr/bin/env python3
"""Independent standard-library verifier for Protocol 018 toy receipts."""

import argparse
import copy
import hashlib
import hmac
import itertools
import json


PROTOCOL = "PRIMEFIELD-IC-FRACTION-FREE-SCHUR-018"
SCHEMA = "primefield-ic-fraction-free-schur/v1"
MASTER = bytes.fromhex("275c961d3a8402e44bfcec2dab92329f97366320798f022258b0f39aaa8e84dd")
CHARTS = 16


def require(value, message):
    if not value:
        raise ValueError(message)


def zeros(rows, columns):
    return [[0 for _ in range(columns)] for _ in range(rows)]


def identity(size):
    out = zeros(size, size)
    for i in range(size):
        out[i][i] = 1
    return out


def matmul(left, right, p):
    out = zeros(len(left), len(right[0]))
    for i in range(len(left)):
        for k in range(len(right)):
            for j in range(len(right[0])):
                out[i][j] = (out[i][j] + left[i][k] * right[k][j]) % p
    return out


def rank(matrix, p):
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
            if i != row and work[i][column]:
                scale = work[i][column]
                work[i] = [(x - scale * y) % p for x, y in zip(work[i], work[row])]
        row += 1
    return row


def determinant(matrix, p):
    if not matrix:
        return 1
    work = [[value % p for value in row] for row in matrix]
    answer = 1
    for column in range(len(work)):
        pivot = next((i for i in range(column, len(work)) if work[i][column]), None)
        if pivot is None:
            return 0
        if pivot != column:
            work[column], work[pivot] = work[pivot], work[column]
            answer = -answer
        pivot_value = work[column][column]
        answer = answer * pivot_value % p
        inverse = pow(pivot_value, -1, p)
        for i in range(column + 1, len(work)):
            scale = work[i][column] * inverse % p
            for j in range(column + 1, len(work)):
                work[i][j] = (work[i][j] - scale * work[column][j]) % p
    return answer % p


def word(message):
    return int.from_bytes(hmac.new(MASTER, message.encode(), hashlib.sha256).digest(), "big")


def chart_matrix(p, d, chart, side):
    permutation = list(range(d))
    entry = 0
    for end in range(d - 1, 0, -1):
        message = (f"primefield-ic-fraction-free-schur/chart/v1\0"
                   f"{p}/{d}/{chart}/{side}/permutation/{entry}")
        choice = word(message) % (end + 1)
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
            lower[row][column] = word(message) % p
        for column in range(row + 1, d):
            message = (f"primefield-ic-fraction-free-schur/chart/v1\0"
                       f"{p}/{d}/{chart}/{side}/upper/{row * d + column}")
            upper[row][column] = word(message) % p
    return matmul(matmul(pi, lower, p), upper, p)


def toy_value(toy_id, component, index, p, retry=0):
    message = (f"primefield-ic-fraction-free-schur/toy/v1\0"
               f"{toy_id}/{component}/{index}/retry/{retry}")
    return word(message) % p


def toy_matrix(toy_id, component, rows, columns, p, retry=0):
    return [[toy_value(toy_id, component, i * columns + j, p, retry)
             for j in range(columns)] for i in range(rows)]


def build_toy(toy_id, p, d, r):
    rest = [toy_matrix(toy_id, f"M{i}", d, d, p) for i in range(1, 4)]
    planted = tuple(toy_value(toy_id, "planted_t", i, p) for i in range(3))
    retry_x = 0
    x = toy_matrix(toy_id, "X", d, r, p, retry_x)
    while rank(x, p) != r:
        retry_x += 1
        x = toy_matrix(toy_id, "X", d, r, p, retry_x)
    retry_y = 0
    y = toy_matrix(toy_id, "Y", r, d, p, retry_y)
    while rank(y, p) != r:
        retry_y += 1
        y = toy_matrix(toy_id, "Y", r, d, p, retry_y)
    planted_matrix = matmul(x, y, p)
    m0 = [[(planted_matrix[i][j] - sum(planted[k] * rest[k][i][j]
                                       for k in range(3))) % p
           for j in range(d)] for i in range(d)]
    return [m0] + rest, planted, retry_x, retry_y


def evaluate(coefficients, triple, p):
    weights = (1,) + triple
    d = len(coefficients[0])
    return [[sum(weights[k] * coefficients[k][i][j] for k in range(4)) % p
             for j in range(d)] for i in range(d)]


def border(matrix, r, i, j):
    rows = list(range(r)) + [r + i]
    columns = list(range(r)) + [r + j]
    return [[matrix[x][y] for y in columns] for x in rows]


def transform_chart(coefficients, p, chart):
    d = len(coefficients[0])
    left = chart_matrix(p, d, chart, "left")
    right = chart_matrix(p, d, chart, "right")
    return [matmul(matmul(left, matrix, p), right, p) for matrix in coefficients]


def chart_accept(transformed, triple, p):
    d = len(transformed[0])
    matrix = evaluate(transformed, triple, p)
    r = d - 4
    pivot_det = determinant([row[:r] for row in matrix[:r]], p)
    numerators = [determinant(border(matrix, r, i, j), p)
                  for i in range(4) for j in range(4)]
    return pivot_det != 0 and not any(numerators)


def digest_json(value):
    payload = json.dumps(value, sort_keys=True, separators=(",", ":")).encode()
    return hashlib.sha256(payload).hexdigest()


def reconstruct_toy(toy_id, p, d, r):
    coefficients, planted, retry_x, retry_y = build_toy(toy_id, p, d, r)
    charts = [transform_chart(coefficients, p, chart) for chart in range(CHARTS)]
    exact = []
    covered = []
    chart_hits = [0] * CHARTS
    for triple in itertools.product(range(p), repeat=3):
        if rank(evaluate(coefficients, triple, p), p) == r:
            exact.append(triple)
        accepted = False
        for chart, transformed in enumerate(charts):
            if chart_accept(transformed, triple, p):
                chart_hits[chart] += 1
                accepted = True
        if accepted:
            covered.append(triple)
    require(exact == covered, toy_id + " coverage")
    require(planted in exact, toy_id + " planted point")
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


def reconstruct_singular_control(p=11, r=4):
    d = r + 4
    matrix = zeros(d, d)
    for i in range(r):
        matrix[i][i] = 1
    valid_det = determinant([row[:r] for row in matrix[:r]], p)
    valid_nums = [determinant(border(matrix, r, i, j), p)
                  for i in range(4) for j in range(4)]
    order = list(range(d))
    order[r - 1], order[r] = order[r], order[r - 1]
    forced = [[matrix[order[i]][order[j]] for j in range(d)] for i in range(d)]
    forced_det = determinant([row[:r] for row in forced[:r]], p)
    forced_nums = [determinant(border(forced, r, i, j), p)
                   for i in range(4) for j in range(4)]
    require(valid_det != 0 and not any(valid_nums), "valid singular reconstruction")
    require(forced_det == 0 and not any(forced_nums), "forced singular reconstruction")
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


def reconstruct_document():
    return {
        "schema": SCHEMA,
        "protocol_id": PROTOCOL,
        "kind": "toy_controls",
        "charts": CHARTS,
        "toys": [
            reconstruct_toy("toy-p7-d6-nullity4", 7, 6, 2),
            reconstruct_toy("toy-p11-d8-nullity4", 11, 8, 4),
        ],
        "singular_chart": reconstruct_singular_control(),
        "decision": "TOY_CONTROLS_PASS",
    }


def verify_document(document, expected=None):
    require(document.get("schema") == SCHEMA and document.get("protocol_id") == PROTOCOL,
            "identity")
    require(document.get("kind") == "toy_controls" and document.get("charts") == CHARTS,
            "kind")
    require(len(document.get("toys", [])) == 2, "toys")
    if expected is None:
        expected = reconstruct_document()
    require(document == expected, "canonical receipt mismatch")
    return expected


def set_path(document, path, value):
    target = document
    for component in path[:-1]:
        target = target[component]
    target[path[-1]] = value


def mutation_receipt(document, expected):
    mutations = [
        ("protocol_id", ["protocol_id"], PROTOCOL + "-mutated"),
        ("chart_count", ["charts"], CHARTS - 1),
        ("affine_coefficient_digest", ["toys", 0, "coefficient_digest"], "0" * 64),
        ("planted_coordinate", ["toys", 0, "planted", 0],
         (document["toys"][0]["planted"][0] + 1) % document["toys"][0]["p"]),
        ("recovered_triple", ["toys", 0, "rank_r_triples", 0, 0],
         (document["toys"][0]["rank_r_triples"][0][0] + 1) % document["toys"][0]["p"]),
        ("chart_hit", ["toys", 1, "chart_hits", 0],
         document["toys"][1]["chart_hits"][0] + 1),
        ("rank_count", ["toys", 1, "rank_r_count"],
         document["toys"][1]["rank_r_count"] + 1),
        ("singular_determinant", ["singular_chart", "forced_singular", "determinant"], 1),
        ("singular_accept", ["singular_chart", "forced_singular", "accept"], True),
        ("decision", ["decision"], "TOY_CONTROLS_FAIL"),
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
        "schema": "primefield-ic-fraction-free-schur-verification/v1",
        "protocol_id": PROTOCOL,
        "status": "PASS",
    }
    if args.mutations:
        output["mutations"] = mutation_receipt(document, expected)
    print(json.dumps(output, sort_keys=True, separators=(",", ":")))


if __name__ == "__main__":
    main()
