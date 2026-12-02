#!/usr/bin/env python3
"""Independent verifier for frozen Protocol 013 residual completion."""

import argparse
import copy
import hashlib
import importlib.util
import itertools
import json
import sys
from pathlib import Path

PROTOCOL = "PRIMEFIELD-IC-ELLIPTIC-NORMAL-RESIDUAL-QUINTIC-013"
SCHEMA = "primefield-ic-elliptic-normal-residual-quintic/v1"
MASTER_HEX = "8142efd53139ea26c8a978378ec85ca2438a29881d73e85f12b0264440450d14"
MASTER_LABEL = "isogeny-labs/crypto/primefield-ic/elliptic-normal-residual-quintic/013/2026-11-30/v1"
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


def load_independent_core():
    path = Path(__file__).parents[1] / "primefield_ic_elliptic_normal_dual_pair_lines_20261130" / "verify_result.py"
    spec = importlib.util.spec_from_file_location("protocol011_independent", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


V = load_independent_core()
G = V.G


def canonical_row(point, target, p, control=False):
    x, y = point
    r, s = target
    if control:
        return V.projective((x - r, x * x - r * r, s - y, r * s - x * y), p)
    return V.projective((x - r, x * x - r * r, y + s, x * y + r * s), p)


def clean(poly, p):
    out = [entry % p for entry in poly]
    while len(out) > 1 and not out[-1]:
        out.pop()
    return out


def blank_cost():
    return {
        "labeled_triples": 0,
        "rank_three_triples": 0,
        "dependent_triples": 0,
        "unique_sections": 0,
        "norm_multiplications": 0,
        "norm_additions": 0,
        "synthetic_divisions": 0,
        "synthetic_multiplications": 0,
        "synthetic_additions": 0,
        "nonzero_remainders": 0,
        "constant_quotients": 0,
        "linear_quotients": 0,
        "exceptional_quotients": 0,
        "residual_abscissas": 0,
        "evaluation_multiplications": 0,
        "evaluation_additions": 0,
        "field_inversions": 0,
        "zero_denominators": 0,
        "ordinate_branches": 0,
        "base_hash_probes": 0,
        "exact_replay_trials": 0,
        "exact_replay_hits": 0,
        "duplicate_recoveries": 0,
    }


def multiply(left, right, p, work):
    result = [0] * (len(left) + len(right) - 1)
    for i, u in enumerate(left):
        for j, v in enumerate(right):
            term = u * v % p
            work["norm_multiplications"] += 1
            if result[i + j]:
                work["norm_additions"] += 1
            result[i + j] = (result[i + j] + term) % p
    return clean(result, p)


def subtract(left, right, p, work):
    result = []
    for i in range(max(len(left), len(right))):
        result.append(((left[i] if i < len(left) else 0) - (right[i] if i < len(right) else 0)) % p)
        work["norm_additions"] += 1
    return clean(result, p)


def divide_linear(poly, root, p, work):
    poly = clean(poly, p)
    if len(poly) <= 1:
        return [0], poly[0]
    degree = len(poly) - 1
    carried = [0] * (degree + 1)
    carried[degree] = poly[degree]
    for index in range(degree - 1, -1, -1):
        carried[index] = (poly[index] + root * carried[index + 1]) % p
        work["synthetic_multiplications"] += 1
        work["synthetic_additions"] += 1
    return clean(carried[1:], p), carried[0]


def evaluate(poly, x, p, work=None):
    result = 0
    for coefficient in reversed(poly):
        result = (result * x + coefficient) % p
        if work is not None:
            work["evaluation_multiplications"] += 1
            work["evaluation_additions"] += 1
    return result


def null_vector(rows, p):
    reduced, pivots = V.row_reduce(rows, p)
    if len(pivots) != 3:
        return None
    free = [index for index in range(4) if index not in pivots]
    require(len(free) == 1, "kernel dimension")
    vector = [0, 0, 0, 0]
    vector[free[0]] = 1
    for row_index in (2, 1, 0):
        pivot = pivots[row_index]
        vector[pivot] = -sum(
            reduced[row_index][j] * vector[j] for j in range(pivot + 1, 4)
        ) % p
    return V.projective(vector, p)


def norm_data(theta, target, p, a, b, work):
    a1, a2, b0, b1 = theta
    r, s = target
    a0 = (s * b0 + r * s * b1 - r * a1 - r * r * a2) % p
    avec = [a0, a1, a2]
    bvec = [b0, b1]
    norm = subtract(
        multiply(avec, avec, p, work),
        multiply([b, a, 0, 1], multiply(bvec, bvec, p, work), p, work),
        p,
        work,
    )
    return avec, bvec, norm


def triples(base):
    for chosen in itertools.combinations(range(len(base)), 3):
        if len({base[index][0] for index in chosen}) == 3:
            yield chosen


def reconstruct_residual(base, target, p, a, b, rows, control):
    by_x = {}
    for index, point in enumerate(base):
        by_x.setdefault(point[0], []).append(index)
    work = blank_cost()
    section_set = set()
    witnesses = set()
    audit = None
    for chosen in triples(base):
        work["labeled_triples"] += 1
        theta = null_vector([rows[index] for index in chosen], p)
        if theta is None:
            work["dependent_triples"] += 1
            continue
        work["rank_three_triples"] += 1
        section_set.add(theta)
        avec, bvec, norm = norm_data(theta, target, p, a, b, work)
        quotient = list(norm)
        roots = [target[0]] + [base[index][0] for index in chosen]
        remainders = []
        for root in roots:
            quotient, remainder = divide_linear(quotient, root, p, work)
            work["synthetic_divisions"] += 1
            remainders.append(remainder)
        if any(remainders):
            work["nonzero_remainders"] += 1
            continue
        quotient = clean(quotient, p)
        residual_x = None
        if quotient == [0]:
            work["exceptional_quotients"] += 1
        elif len(quotient) == 1:
            work["constant_quotients"] += 1
        elif len(quotient) == 2 and quotient[1]:
            work["linear_quotients"] += 1
            work["field_inversions"] += 1
            residual_x = -quotient[0] * pow(quotient[1], -1, p) % p
            work["residual_abscissas"] += 1
        else:
            work["exceptional_quotients"] += 1
        certificate = {
            "chosen": list(chosen),
            "theta": list(theta),
            "norm": norm,
            "division_roots": roots,
            "remainders": remainders,
            "quotient": quotient,
            "residual_x": residual_x,
        }
        if audit is None or (audit["residual_x"] is None and residual_x is not None):
            audit = certificate
        if residual_x is None:
            continue
        aval = evaluate(avec, residual_x, p, work)
        bval = evaluate(bvec, residual_x, p, work)
        points = []
        if bval:
            work["field_inversions"] += 1
            ordinate = -aval * pow(bval, -1, p) % p
            if control:
                ordinate = -ordinate % p
            points.append((residual_x, ordinate))
        elif aval == 0:
            work["zero_denominators"] += 1
            points.extend(base[index] for index in by_x.get(residual_x, ()))
        for point in points:
            work["ordinate_branches"] += 1
            work["base_hash_probes"] += 1
            for residual_index in by_x.get(residual_x, ()):
                if base[residual_index] != point:
                    continue
                ids = tuple(sorted(chosen + (residual_index,)))
                if len(set(ids)) != 4 or len({base[index][0] for index in ids}) != 4:
                    continue
                work["exact_replay_trials"] += 1
                if G.point_sum(base, ids, p, a) == target:
                    work["exact_replay_hits"] += 1
                    witnesses.add(ids)
    work["unique_sections"] = len(section_set)
    work["duplicate_recoveries"] = work["exact_replay_hits"] - len(witnesses)
    return sorted(witnesses), work, audit


def reconstruct_group_triples(base, target, p, a):
    lookup = {point: index for index, point in enumerate(base)}
    found = set()
    count = additions = probes = hits = 0
    for chosen in triples(base):
        count += 1
        partial = G.add_points(base[chosen[0]], base[chosen[1]], p, a)
        partial = G.add_points(partial, base[chosen[2]], p, a)
        negative = G.INF if partial is G.INF else (partial[0], -partial[1] % p)
        residual = G.add_points(target, negative, p, a)
        additions += 3
        probes += 1
        residual_index = lookup.get(residual)
        if residual_index is None:
            continue
        ids = tuple(sorted(chosen + (residual_index,)))
        if len(set(ids)) == 4 and len({base[index][0] for index in ids}) == 4:
            hits += 1
            found.add(ids)
    return sorted(found), {
        "labeled_triples": count,
        "group_additions": additions,
        "base_hash_probes": probes,
        "raw_hits": hits,
        "duplicate_recoveries": hits - len(found),
    }


def pair_stats(base, target, p, a):
    table = {}
    pairs = 0
    for i, j in itertools.combinations(range(len(base)), 2):
        if base[i][0] == base[j][0]:
            continue
        pairs += 1
        value = G.add_points(base[i], base[j], p, a)
        table.setdefault(value, []).append((i, j))
    joins = 0
    for value, lefts in table.items():
        negative = G.INF if value is G.INF else (value[0], -value[1] % p)
        need = G.add_points(target, negative, p, a)
        joins += len(lefts) * len(table.get(need, ()))
    return {
        "pair_additions": pairs,
        "table_keys": len(table),
        "complement_additions": len(table),
        "join_trials": joins,
    }


def verify_cell(cell, fixture):
    panel, p, a, b, n, arm = fixture
    require((cell["panel"], cell["p"], cell["a"], cell["b"], cell["n"], cell["arm"]) == fixture, "cell identity")
    base, valid_x = G.factor_base(p, a, b, n)
    target, planted, target_seed = G.derive_target(p, a, b, n, arm, base)
    require(cell["target"] == list(target) and cell["target_seed"] == target_seed, "target")
    require(cell["planted_ids"] == planted, "planted")
    require(cell["base_points"] == len(base) and cell["base_x"] == len(valid_x), "base census")
    labels = [point[0] for point in base]
    truth = V.direct_witnesses(base, target, p, a)
    require(cell["ground_witness_count"] == len(truth), "ground count")
    require(cell["ground_witness_hash"] == G.solution_hash(truth), "ground hash")
    require(cell["pair_sum"] == pair_stats(base, target, p, a), "pair statistics")

    rows = [canonical_row(point, target, p) for point in base]
    wrong_rows = [canonical_row(point, target, p, True) for point in base]
    require(cell["candidate_rows"] == [list(row) for row in rows], "corrected row")
    require(cell["orientation_control_rows"] == [list(row) for row in wrong_rows], "control row")
    candidate, candidate_cost, audit = reconstruct_residual(base, target, p, a, b, rows, False)
    require(cell["candidate_witness_count"] == len(candidate), "candidate count")
    require(cell["candidate_witness_hash"] == G.solution_hash(candidate), "candidate hash")
    require(cell["candidate_exact_match"] == (candidate == truth), "candidate exact")
    require(cell["candidate_planted_replayed"] == (arm != "planted" or tuple(planted) in set(candidate)), "candidate planted")
    require(cell["candidate_cost"] == candidate_cost, "candidate cost")
    require(cell["candidate_audit"] == audit, "candidate audit")

    wrong, wrong_cost, wrong_audit = reconstruct_residual(base, target, p, a, b, wrong_rows, True)
    require(cell["orientation_control_witness_count"] == len(wrong), "control count")
    require(cell["orientation_control_witness_hash"] == G.solution_hash(wrong), "control hash")
    require(cell["orientation_control_cost"] == wrong_cost, "control cost")
    require(cell["orientation_control_audit"] == wrong_audit, "control audit")

    group, group_cost = reconstruct_group_triples(base, target, p, a)
    require(cell["generic_triple_witness_count"] == len(group), "group triple count")
    require(cell["generic_triple_witness_hash"] == G.solution_hash(group), "group triple hash")
    require(cell["generic_triple_exact_match"] == (group == truth), "group triple exact")
    require(cell["generic_triple_planted_replayed"] == (arm != "planted" or tuple(planted) in set(group)), "group triple planted")
    require(cell["generic_triple_cost"] == group_cost, "group triple cost")
    line_metrics, _, _ = V.locator(rows, labels, p)
    require(cell["pair_line_control"] == line_metrics, "pair line control")


def expected_decision(cells):
    valid = all(
        cell["candidate_exact_match"]
        and cell["candidate_planted_replayed"]
        and cell["generic_triple_exact_match"]
        and cell["generic_triple_planted_replayed"]
        and cell["candidate_cost"]["nonzero_remainders"] == 0
        and cell["candidate_cost"]["exceptional_quotients"] == 0
        for cell in cells
    )
    if not valid:
        return "INVALID_EXPERIMENT", {}
    oos = [cell for cell in cells if cell["panel"] == "oos"]
    nonempty = [cell for cell in cells if cell["ground_witness_count"] > 0]
    below = len(oos) == 10 and all(cell["candidate_cost"]["rank_three_triples"] < cell["pair_line_control"]["line_point_visits"] for cell in oos)
    dominated = bool(nonempty) and all(cell["candidate_cost"]["rank_three_triples"] > cell["pair_sum"]["pair_additions"] for cell in nonempty)
    decision = (
        "RESIDUAL_QUINTIC_LINE_SCAN_ADVANCE_BUT_TRIPLE_DOMINATED"
        if below and dominated
        else "RESIDUAL_QUINTIC_COMPONENT_ADVANCE"
        if below
        else "RESIDUAL_QUINTIC_NO_COMPONENT_ADVANCE"
    )
    summary = {
        "cells": len(cells),
        "oos_cells": len(oos),
        "nonempty_cells": len(nonempty),
        "witnesses": sum(cell["ground_witness_count"] for cell in cells),
        "candidate_recovered_witnesses": sum(cell["candidate_witness_count"] for cell in cells),
        "orientation_control_recovered_witnesses": sum(cell["orientation_control_witness_count"] for cell in cells),
        "generic_triple_recovered_witnesses": sum(cell["generic_triple_witness_count"] for cell in cells),
        "rank_three_triples": sum(cell["candidate_cost"]["rank_three_triples"] for cell in cells),
        "dependent_triples": sum(cell["candidate_cost"]["dependent_triples"] for cell in cells),
        "linear_quotients": sum(cell["candidate_cost"]["linear_quotients"] for cell in cells),
        "constant_quotients": sum(cell["candidate_cost"]["constant_quotients"] for cell in cells),
        "candidate_replay_trials": sum(cell["candidate_cost"]["exact_replay_trials"] for cell in cells),
        "candidate_duplicate_recoveries": sum(cell["candidate_cost"]["duplicate_recoveries"] for cell in cells),
        "pair_line_point_visits": sum(cell["pair_line_control"]["line_point_visits"] for cell in cells),
        "generic_pair_additions": sum(cell["pair_sum"]["pair_additions"] for cell in cells),
        "oos_below_pair_line_visits": sum(cell["candidate_cost"]["rank_three_triples"] < cell["pair_line_control"]["line_point_visits"] for cell in oos),
        "all_nonempty_cells_triple_dominated": dominated,
        "planted_candidate_replays": sum(cell["candidate_planted_replayed"] for cell in cells if cell["arm"] == "planted"),
        "planted_generic_triple_replays": sum(cell["generic_triple_planted_replayed"] for cell in cells if cell["arm"] == "planted"),
    }
    return decision, summary


def fixture_sequence():
    return [(panel, p, a, b, n, arm) for panel, p, a, b, sizes in FIXTURES for n in sizes for arm in ("fresh", "planted")]


def verify_document(document):
    require(document["schema"] == SCHEMA, "schema")
    require(document["protocol_id"] == PROTOCOL, "protocol")
    require(document["master_label"] == MASTER_LABEL and document["master_seed_hex"] == MASTER_HEX, "master custody")
    fixtures = fixture_sequence()
    require(len(document["cells"]) == len(fixtures) == 22, "cell count")
    for cell, fixture in zip(document["cells"], fixtures):
        verify_cell(cell, fixture)
    decision, summary = expected_decision(document["cells"])
    require(document["decision"] == decision, "decision")
    require(document["summary"] == summary, "summary")
    return decision, summary


def mutations(document):
    def altered(name, action):
        candidate = copy.deepcopy(document)
        action(candidate)
        return name, candidate

    planted = next(i for i, cell in enumerate(document["cells"]) if cell["arm"] == "planted")
    return [
        altered("target", lambda d: d["cells"][0]["target"].__setitem__(0, d["cells"][0]["target"][0] + 1)),
        altered("corrected_row", lambda d: d["cells"][0]["candidate_rows"][0].__setitem__(0, d["cells"][0]["candidate_rows"][0][0] + 1)),
        altered("norm_coefficient", lambda d: d["cells"][0]["candidate_audit"]["norm"].__setitem__(0, d["cells"][0]["candidate_audit"]["norm"][0] + 1)),
        altered("synthetic_remainder", lambda d: d["cells"][0]["candidate_audit"]["remainders"].__setitem__(0, 1)),
        altered("residual_abscissa", lambda d: d["cells"][0]["candidate_audit"].__setitem__("residual_x", d["cells"][0]["candidate_audit"]["residual_x"] + 1)),
        altered("witness_hash", lambda d: d["cells"][0].__setitem__("candidate_witness_hash", "00" * 32)),
        altered("line_visit_control", lambda d: d["cells"][0]["pair_line_control"].__setitem__("line_point_visits", d["cells"][0]["pair_line_control"]["line_point_visits"] + 1)),
        altered("planted_replay", lambda d: d["cells"][planted].__setitem__("candidate_planted_replayed", False)),
        altered("decision", lambda d: d.__setitem__("decision", "RESIDUAL_QUINTIC_COMPONENT_ADVANCE")),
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
        "rank_three_triples_reconstructed": summary["rank_three_triples"],
        "mutations": receipts,
        "all_mutations_rejected": all(item["rejected"] for item in receipts),
        "verifier_boundary": "direct four-subset truth; independent row, norm, synthetic-division, residual, group-triple, and pair-line reconstruction; no Protocol-013 producer import",
    }


def selftest():
    work = blank_cost()
    quotient, remainder = divide_linear([2, 28, 1], 1, 31, work)
    assert quotient == [29, 1] and remainder == 0
    rows = [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0)]
    assert null_vector(rows, 7) == (0, 0, 0, 1)
    print("residual quintic independent verifier selftest: pass")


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
