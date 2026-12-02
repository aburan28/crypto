#!/usr/bin/env python3
"""Independent verifier for Protocol 015; imports no producer module."""

import argparse
import copy
import hashlib
import hmac
import itertools
import json
from pathlib import Path

PROTOCOL = "PRIMEFIELD-IC-ELLIPTIC-NORMAL-CREMONA-PAIR-CODE-015"
MASTER_HEX = "b073cda9bcb7d6106a483feddd19bc4df49aa23f9e40add02c6c12158bf272ed"
PAIR014_RESULT_SHA256 = "22441b32d102cc590357bcc1d60cdb249de152cfae4257c609622b95e6c524be"
PAIR014_VERIFY_SHA256 = "675e604c41857376b53d0157ee50e912d7450d01922a1368ff481f5b4acddab6"
INF = None


class Failure(Exception):
    pass


def require(condition, message):
    if not condition:
        raise Failure(message)


def rhs(x, p, a, b):
    return (x**3 + a * x + b) % p


def add(left, right, p, a):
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


def factor_base(p, a, b, n):
    out = []
    for x in range(1, p):
        if pow(x, n, p) != 1:
            continue
        for y in range(p):
            if y * y % p == rhs(x, p, a, b):
                out.append((x, y))
    return sorted(out)


def embed(point, p):
    x, y = point
    return 1, x, y, x * x % p, x * y % p


def quadric_coefficients(a, b, p):
    rows = [[0] * 15 for _ in range(5)]
    rows[0][5], rows[0][3] = 1, p - 1
    rows[1][6], rows[1][4] = 1, p - 1
    rows[2][9], rows[2][7], rows[2][1], rows[2][0] = 1, p - 1, -a % p, -b % p
    rows[3][10], rows[3][8] = 1, p - 1
    rows[4][11], rows[4][12], rows[4][3], rows[4][1] = 1, p - 1, -a % p, -b % p
    return rows


def quad_monomials(z, p):
    return [z[i] * z[j] % p for i in range(5) for j in range(i, 5)]


def evaluate_quadrics(z, coefficients, p):
    monomials = quad_monomials(z, p)
    return tuple(sum(x * y for x, y in zip(row, monomials)) % p for row in coefficients)


def polar(left, right, coefficients, p):
    total = tuple((x + y) % p for x, y in zip(left, right))
    ql = evaluate_quadrics(left, coefficients, p)
    qr = evaluate_quadrics(right, coefficients, p)
    qt = evaluate_quadrics(total, coefficients, p)
    return tuple((qt[i] - ql[i] - qr[i]) % p for i in range(5))


def projective_sum(code, p):
    c0, c1, c2, c3, _ = code
    return c0 * c2 % p, (c0 * c3 - c1 * c2) % p, c0 * c0 % p


def normalize(value, p):
    inverse = pow(value[2], -1, p)
    return value[0] * inverse % p, value[1] * inverse % p


def pairs(base):
    return [(i, j) for i, j in itertools.combinations(range(len(base)), 2) if base[i][0] != base[j][0]]


def solution_hash(rows):
    encoded = sorted(set(",".join(map(str, sorted(row))) + "," for row in rows))
    return hashlib.sha256("".join(row + "\n" for row in encoded).encode()).hexdigest()


def work():
    return {"additions": 0, "multiplications": 0, "inversions": 0}


def charged_add(left, right, p, a, ledger):
    if left is INF:
        return right
    if right is INF:
        return left
    x1, y1 = left
    x2, y2 = right
    if x1 == x2 and (y1 + y2) % p == 0:
        ledger["additions"] += 1
        return INF
    if left == right:
        if y1 == 0:
            return INF
        numerator = (3 * x1 * x1 + a) % p
        denominator = 2 * y1 % p
        ledger["multiplications"] += 1
        ledger["additions"] += 4
    else:
        numerator = (y2 - y1) % p
        denominator = (x2 - x1) % p
        ledger["additions"] += 2
    slope = numerator * pow(denominator, -1, p) % p
    x3 = (slope * slope - x1 - x2) % p
    y3 = (slope * ((x1 - x3) % p) - y1) % p
    ledger["inversions"] += 1
    ledger["multiplications"] += 3
    ledger["additions"] += 4
    return x3, y3


def join(pair_ids, sums, target, base, p, a, replay_target=None):
    table = {}
    for pair_id, value in zip(pair_ids, sums):
        table.setdefault(value, []).append(pair_id)
    complement, replay = work(), work()
    found = set()
    join_trials = replay_trials = replay_hits = 0
    expected = target if replay_target is None else replay_target
    for value, lefts in table.items():
        need = charged_add(target, (value[0], -value[1] % p), p, a, complement)
        for left in lefts:
            for right in table.get(need, ()):
                join_trials += 1
                chosen = tuple(sorted(left + right))
                if len(chosen) != 4 or len({base[i][0] for i in chosen}) != 4:
                    continue
                replay_trials += 1
                total = INF
                for index in chosen:
                    total = charged_add(total, base[index], p, a, replay)
                if total == expected:
                    replay_hits += 1
                    found.add(chosen)
    return sorted(found), complement, replay, join_trials, replay_trials, replay_hits


def total_ops(*parts):
    out = work()
    for part in parts:
        for key in out:
            out[key] += part[key]
    out["charged_field_operations"] = sum(out.values())
    return out


def matrix_inverse(matrix, p):
    size = len(matrix)
    augmented = [[value % p for value in row] + [int(i == j) for j in range(size)] for i, row in enumerate(matrix)]
    for column in range(size):
        pivot = next((i for i in range(column, size) if augmented[i][column]), None)
        require(pivot is not None, "singular basis matrix")
        augmented[column], augmented[pivot] = augmented[pivot], augmented[column]
        inverse = pow(augmented[column][column], -1, p)
        augmented[column] = [value * inverse % p for value in augmented[column]]
        for i in range(size):
            if i != column and augmented[i][column]:
                scale = augmented[i][column]
                augmented[i] = [(x - scale * y) % p for x, y in zip(augmented[i], augmented[column])]
    return [row[size:] for row in augmented]


def verify_cell(cell):
    p, a, b, n = (cell[key] for key in ("p", "a", "b", "n"))
    require((4 * a**3 + 27 * b**2) % p != 0, "singular cell")
    coefficients = quadric_coefficients(a, b, p)
    require(cell["quadrics"] == coefficients, "quadric coefficients")
    base = factor_base(p, a, b, n)
    require(len(base) == cell["base_points"], "base size")
    target = tuple(cell["target"])
    require(target[1] * target[1] % p == rhs(target[0], p, a, b), "target off curve")
    pair_ids = pairs(base)
    require(len(pair_ids) == cell["eligible_pairs"], "pair count")
    codes, sums = [], []
    contraction_failures = endpoint_failures = 0
    for i, j in pair_ids:
        left, right = embed(base[i], p), embed(base[j], p)
        endpoint_failures += any(evaluate_quadrics(left, coefficients, p)) + any(evaluate_quadrics(right, coefficients, p))
        code = polar(left, right, coefficients, p)
        codes.append(code)
        sums.append(normalize(projective_sum(code, p), p))
        for s, t in ((2, 3), (3, 5)):
            point = tuple((s * x + t * y) % p for x, y in zip(left, right))
            contraction_failures += evaluate_quadrics(point, coefficients, p) != tuple(s * t * value % p for value in code)
    require(endpoint_failures == cell["candidate"]["endpoint_failures"] == 0, "endpoint vanishing")
    require(contraction_failures == cell["candidate"]["contraction_failures"] == 0, "secant contraction")
    require(cell["candidate"]["contraction_checks"] == 2 * len(pair_ids), "contraction count")
    require(cell["candidate"]["first_pair_code"] == list(codes[0]), "first polar code")
    require(cell["candidate"]["first_pair_sum_projective"] == list(projective_sum(codes[0], p)), "first Sigma output")
    require(cell["candidate"]["pair_code_sha256"] == hashlib.sha256(json.dumps(codes, separators=(",", ":")).encode()).hexdigest(), "code hash")
    require(cell["candidate"]["pair_sum_sha256"] == hashlib.sha256(json.dumps(sums, separators=(",", ":")).encode()).hexdigest(), "sum hash")
    direct_sums = [add(base[i], base[j], p, a) for i, j in pair_ids]
    require(sums == direct_sums, "pair sums")
    found, complement, replay, joins, trials, hits = join(pair_ids, sums, target, base, p, a)
    require(len(found) == cell["candidate_witness_count"], "candidate witness count")
    require(solution_hash(found) == cell["candidate_witness_hash"] == cell["ground_witness_hash"], "candidate witness hash")
    require((joins, trials, hits) == (cell["candidate"]["join_trials"], cell["candidate"]["replay_trials"], cell["candidate"]["replay_hits"]), "join counts")
    count = len(pair_ids)
    code_ops = {"additions": 10 * count, "multiplications": 15 * count, "inversions": 0}
    sigma_ops = {"additions": count, "multiplications": 4 * count, "inversions": 0}
    normalization_ops = {"additions": 0, "multiplications": 5 * count, "inversions": 1}
    require(cell["candidate"]["code_operations"] == code_ops, "code operations")
    require(cell["candidate"]["sigma_operations"] == sigma_ops, "Sigma operations")
    require(cell["candidate"]["normalization_operations"] == normalization_ops, "normalization operations")
    require(cell["candidate"]["complement_operations"] == complement, "complement operations")
    require(cell["candidate"]["replay_operations"] == replay, "replay operations")
    require(cell["candidate"]["total_operations"] == total_ops(code_ops, sigma_ops, normalization_ops, complement, replay), "candidate total operations")
    direct_build = {"additions": 6 * count, "multiplications": 6 * count, "inversions": 1}
    require(cell["direct"]["build_operations"] == direct_build, "direct build operations")
    require(cell["direct"]["total_operations"] == total_ops(direct_build, complement, replay), "direct total operations")
    basis = cell["ideal_basis_control"]
    require(matrix_inverse(basis["matrix"], p) == basis["inverse"], "basis inverse")
    require(basis["roundtrip_failures"] == 0, "basis roundtrip")
    for code in codes:
        transformed = [sum(row[j] * code[j] for j in range(5)) % p for row in basis["matrix"]]
        recovered = tuple(sum(row[j] * transformed[j] for j in range(5)) % p for row in basis["inverse"])
        require(recovered == code, "basis transformed code")
    degree = cell["degree_controls"]
    require(degree["true_outputs"]["2"]["frozen_map_in_calibration_kernel"], "frozen degree-two kernel")
    require(degree["true_outputs"]["2"]["frozen_map_holdout_matches"] == degree["holdout_pairs"], "frozen degree-two holdout")
    require(cell["nonideal_control"]["endpoint_nonzero_evaluations"] > 0, "nonideal endpoint control")
    require(cell["nonideal_control"]["contraction_failures"] > 0, "nonideal contraction control")
    wrong = tuple(cell["wrong_target_control"]["target"])
    require(wrong == (target[0], -target[1] % p), "wrong target")
    wrong_found, _, _, wrong_joins, _, _ = join(pair_ids, sums, wrong, base, p, a, replay_target=target)
    require(len(wrong_found) == cell["wrong_target_control"]["witnesses_replayed_to_original_target"], "wrong-target replay")
    require(wrong_joins == cell["wrong_target_control"]["join_trials"], "wrong-target joins")
    require(cell["protocol014"]["candidate_witness_hash"] == cell["ground_witness_hash"], "Protocol 014 witness binding")
    return {
        "pairs": count,
        "witnesses": len(found),
        "candidate_ops": cell["candidate"]["total_operations"]["charged_field_operations"],
        "direct_ops": cell["direct"]["total_operations"]["charged_field_operations"],
    }


def expected_decision(data):
    oos = [cell for cell in data["cells"] if cell["panel"] == "oos"]
    valid = all(
        cell["candidate_exact_match"] and cell["direct_exact_match"]
        and cell["planted_replayed"] and cell["candidate"]["contraction_failures"] == 0
        and cell["ideal_basis_control"]["roundtrip_failures"] == 0
        for cell in data["cells"]
    ) and all(data["synthetic_controls"].values())
    if not valid:
        return "INVALID_EXPERIMENT"
    below_direct = len(oos) == 10 and all(cell["candidate"]["total_operations"]["charged_field_operations"] < cell["direct"]["total_operations"]["charged_field_operations"] for cell in oos)
    below_014 = len(oos) == 10 and all(cell["candidate"]["total_operations"]["charged_field_operations"] < cell["protocol014"]["candidate_charged_field_operations"] for cell in oos)
    if below_direct:
        return "CREMONA_CODE_PAIR_ADVANCE"
    if below_014:
        return "CREMONA_CODE_REPLACES_SYMBOLIC_PENCILS_BUT_GENERIC_DOMINATED"
    return "CREMONA_CODE_NO_COMPONENT_ADVANCE"


def verify(data):
    require(data["protocol_id"] == PROTOCOL, "protocol")
    binding = data["protocol014_binding"]
    require(binding["result_sha256"] == PAIR014_RESULT_SHA256, "Protocol 014 result digest")
    require(binding["verification_sha256"] == PAIR014_VERIFY_SHA256, "Protocol 014 verifier digest")
    require(len(data["cells"]) == 22, "cell count")
    rebuilt = [verify_cell(cell) for cell in data["cells"]]
    require(all(data["synthetic_controls"].values()), "synthetic controls")
    summary = data["summary"]
    require(summary["eligible_pairs"] == sum(item["pairs"] for item in rebuilt), "summary pairs")
    require(summary["ground_witnesses"] == sum(item["witnesses"] for item in rebuilt), "summary witnesses")
    require(summary["candidate_charged_field_operations"] == sum(item["candidate_ops"] for item in rebuilt), "summary candidate operations")
    require(summary["direct_charged_field_operations"] == sum(item["direct_ops"] for item in rebuilt), "summary direct operations")
    require(data["decision"] == expected_decision(data), "decision")
    return {
        "status": "pass",
        "protocol_id": PROTOCOL,
        "cells_rebuilt": len(rebuilt),
        "pairs_rebuilt": sum(item["pairs"] for item in rebuilt),
        "witnesses_rebuilt": sum(item["witnesses"] for item in rebuilt),
        "decision": data["decision"],
    }


def mutation_suite(data):
    mutations = []

    def reject(name, mutate):
        trial = copy.deepcopy(data)
        mutate(trial)
        try:
            verify(trial)
        except Exception:
            mutations.append(name)
            return
        raise Failure(f"accepted mutation: {name}")

    reject("curve", lambda d: d["cells"][0].__setitem__("a", (d["cells"][0]["a"] + 1) % d["cells"][0]["p"]))
    reject("quadric", lambda d: d["cells"][0]["quadrics"][0].__setitem__(0, 1))
    reject("polar", lambda d: d["cells"][0]["candidate"]["first_pair_code"].__setitem__(0, (d["cells"][0]["candidate"]["first_pair_code"][0] + 1) % d["cells"][0]["p"]))
    reject("sigma", lambda d: d["cells"][0]["candidate"]["first_pair_sum_projective"].__setitem__(0, (d["cells"][0]["candidate"]["first_pair_sum_projective"][0] + 1) % d["cells"][0]["p"]))
    reject("basis_inverse", lambda d: d["cells"][0]["ideal_basis_control"]["inverse"][0].__setitem__(0, (d["cells"][0]["ideal_basis_control"]["inverse"][0][0] + 1) % d["cells"][0]["p"]))
    reject("target", lambda d: d["cells"][0]["target"].__setitem__(0, (d["cells"][0]["target"][0] + 1) % d["cells"][0]["p"]))
    reject("witness_hash", lambda d: d["cells"][0].__setitem__("candidate_witness_hash", "0" * 64))
    reject("operation", lambda d: d["cells"][0]["candidate"]["total_operations"].__setitem__("additions", d["cells"][0]["candidate"]["total_operations"]["additions"] + 1))
    reject("protocol014_digest", lambda d: d["protocol014_binding"].__setitem__("result_sha256", "0" * 64))
    reject("decision", lambda d: d.__setitem__("decision", "CREMONA_CODE_PAIR_ADVANCE" if d["decision"] != "CREMONA_CODE_PAIR_ADVANCE" else "INVALID_EXPERIMENT"))
    return mutations


def selftest():
    p, a, b = 31, 5, 10
    base = factor_base(p, a, b, 5)
    i, j = pairs(base)[0]
    coefficients = quadric_coefficients(a, b, p)
    code = polar(embed(base[i], p), embed(base[j], p), coefficients, p)
    require(normalize(projective_sum(code, p), p) == add(base[i], base[j], p, a), "sum selftest")
    print("independent Cremona verifier selftest: pass")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("result", nargs="?")
    parser.add_argument("--selftest", action="store_true")
    parser.add_argument("--mutations", action="store_true")
    args = parser.parse_args()
    if args.selftest:
        selftest()
        return
    if not args.result:
        parser.error("result is required")
    data = json.loads(Path(args.result).read_text())
    receipt = verify(data)
    if args.mutations:
        receipt["mutations_rejected"] = mutation_suite(data)
    print(json.dumps(receipt, sort_keys=True, separators=(",", ":")))


if __name__ == "__main__":
    main()
