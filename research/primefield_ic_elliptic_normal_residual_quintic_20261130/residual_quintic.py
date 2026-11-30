#!/usr/bin/env python3
"""Producer for frozen Protocol 013 residual-quintic completion."""

import argparse
import hashlib
import importlib.util
import itertools
import json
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


def load_protocol012():
    path = Path(__file__).parents[1] / "primefield_ic_elliptic_normal_dual_pair_lines_corrected_20261130" / "corrected_pair_lines.py"
    spec = importlib.util.spec_from_file_location("protocol012_corrected", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


Q = load_protocol012()
P = Q.P
G = Q.G


def trim(poly, p):
    out = [value % p for value in poly]
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return out


def poly_mul(left, right, p, cost):
    out = [0] * (len(left) + len(right) - 1)
    for i, x in enumerate(left):
        for j, y in enumerate(right):
            product = x * y % p
            cost["norm_multiplications"] += 1
            if out[i + j]:
                cost["norm_additions"] += 1
            out[i + j] = (out[i + j] + product) % p
    return trim(out, p)


def poly_sub(left, right, p, cost):
    size = max(len(left), len(right))
    out = []
    for i in range(size):
        x = left[i] if i < len(left) else 0
        y = right[i] if i < len(right) else 0
        out.append((x - y) % p)
        cost["norm_additions"] += 1
    return trim(out, p)


def synthetic_division(poly, root, p, cost):
    poly = trim(poly, p)
    if len(poly) <= 1:
        return [0], poly[0]
    degree = len(poly) - 1
    accum = [0] * (degree + 1)
    accum[degree] = poly[degree]
    for k in range(degree - 1, -1, -1):
        accum[k] = (poly[k] + root * accum[k + 1]) % p
        cost["synthetic_multiplications"] += 1
        cost["synthetic_additions"] += 1
    return trim(accum[1:], p), accum[0]


def eval_poly(poly, x, p, cost=None):
    value = 0
    for coefficient in reversed(poly):
        value = (value * x + coefficient) % p
        if cost is not None:
            cost["evaluation_multiplications"] += 1
            cost["evaluation_additions"] += 1
    return value


def kernel_vector(rows, p):
    reduced, pivots = P.rref(rows, p)
    if len(pivots) != 3:
        return None
    free = [i for i in range(4) if i not in pivots]
    if len(free) != 1:
        raise ValueError("rank-three kernel dimension")
    vector = [0, 0, 0, 0]
    vector[free[0]] = 1
    for row_index in range(2, -1, -1):
        pivot = pivots[row_index]
        vector[pivot] = -sum(
            reduced[row_index][j] * vector[j] for j in range(pivot + 1, 4)
        ) % p
    return P.canonical(vector, p)


def norm_polynomial(theta, target, p, a, b, cost):
    a1, a2, b0, b1 = theta
    r, s = target
    a0 = (s * b0 + r * s * b1 - r * a1 - r * r * a2) % p
    avec = [a0, a1, a2]
    bvec = [b0, b1]
    curve = [b, a, 0, 1]
    asquare = poly_mul(avec, avec, p, cost)
    bsquare = poly_mul(bvec, bvec, p, cost)
    curve_bsquare = poly_mul(curve, bsquare, p, cost)
    norm = poly_sub(asquare, curve_bsquare, p, cost)
    return avec, bvec, norm


def triple_indices(base):
    for chosen in itertools.combinations(range(len(base)), 3):
        if len({base[i][0] for i in chosen}) == 3:
            yield chosen


def new_cost():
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


def complete_by_residual(base, target, p, a, b, rows, orientation):
    by_x = {}
    for index, point in enumerate(base):
        by_x.setdefault(point[0], []).append(index)
    cost = new_cost()
    sections = set()
    found = set()
    audit = None
    for chosen in triple_indices(base):
        cost["labeled_triples"] += 1
        theta = kernel_vector([rows[i] for i in chosen], p)
        if theta is None:
            cost["dependent_triples"] += 1
            continue
        cost["rank_three_triples"] += 1
        sections.add(theta)
        avec, bvec, norm = norm_polynomial(theta, target, p, a, b, cost)
        quotient = list(norm)
        roots = [target[0]] + [base[i][0] for i in chosen]
        remainders = []
        for root in roots:
            quotient, remainder = synthetic_division(quotient, root, p, cost)
            cost["synthetic_divisions"] += 1
            remainders.append(remainder)
        if any(remainders):
            cost["nonzero_remainders"] += 1
            continue
        quotient = trim(quotient, p)
        residual_x = None
        if quotient == [0]:
            cost["exceptional_quotients"] += 1
        elif len(quotient) == 1:
            cost["constant_quotients"] += 1
        elif len(quotient) == 2 and quotient[1] != 0:
            cost["linear_quotients"] += 1
            cost["field_inversions"] += 1
            residual_x = -quotient[0] * pow(quotient[1], -1, p) % p
            cost["residual_abscissas"] += 1
        else:
            cost["exceptional_quotients"] += 1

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
        aval = eval_poly(avec, residual_x, p, cost)
        bval = eval_poly(bvec, residual_x, p, cost)
        candidates = []
        if bval:
            cost["field_inversions"] += 1
            y = -aval * pow(bval, -1, p) % p
            if orientation == "control":
                y = -y % p
            candidates.append((residual_x, y))
        elif aval == 0:
            cost["zero_denominators"] += 1
            candidates.extend(base[i] for i in by_x.get(residual_x, ()))
        for point in candidates:
            cost["ordinate_branches"] += 1
            cost["base_hash_probes"] += 1
            for residual_index in by_x.get(residual_x, ()):
                if base[residual_index] != point:
                    continue
                ids = tuple(sorted(chosen + (residual_index,)))
                if len(set(ids)) != 4 or len({base[i][0] for i in ids}) != 4:
                    continue
                cost["exact_replay_trials"] += 1
                if G.point_sum(base, ids, p, a) == target:
                    cost["exact_replay_hits"] += 1
                    found.add(ids)
    cost["unique_sections"] = len(sections)
    cost["duplicate_recoveries"] = cost["exact_replay_hits"] - len(found)
    return sorted(found), cost, audit


def generic_triple_completion(base, target, p, a):
    by_point = {point: i for i, point in enumerate(base)}
    found = set()
    triples = 0
    additions = 0
    probes = 0
    hits = 0
    for chosen in triple_indices(base):
        triples += 1
        partial = G.add_points(base[chosen[0]], base[chosen[1]], p, a)
        partial = G.add_points(partial, base[chosen[2]], p, a)
        negative = G.INF if partial is G.INF else (partial[0], -partial[1] % p)
        residual = G.add_points(target, negative, p, a)
        additions += 3
        probes += 1
        residual_index = by_point.get(residual)
        if residual_index is None:
            continue
        ids = tuple(sorted(chosen + (residual_index,)))
        if len(set(ids)) == 4 and len({base[i][0] for i in ids}) == 4:
            hits += 1
            found.add(ids)
    return sorted(found), {
        "labeled_triples": triples,
        "group_additions": additions,
        "base_hash_probes": probes,
        "raw_hits": hits,
        "duplicate_recoveries": hits - len(found),
    }


def solve_cell(panel, p, a, b, n, arm):
    base, valid_x = G.factor_base(p, a, b, n)
    target, planted, target_seed = G.derive_target(p, a, b, n, arm, base)
    labels = [point[0] for point in base]
    corrected_rows = [Q.corrected_row(point, target, p) for point in base]
    control_rows = [Q.wrong_orientation_row(point, target, p) for point in base]

    ground, pair_cost = P.pair_sum_control(base, target, p, a)
    candidate, candidate_cost, audit = complete_by_residual(
        base, target, p, a, b, corrected_rows, "corrected"
    )
    wrong, wrong_cost, wrong_audit = complete_by_residual(
        base, target, p, a, b, control_rows, "control"
    )
    triple, triple_cost = generic_triple_completion(base, target, p, a)
    pair_lines = P.incidence_locator(corrected_rows, labels, p)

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
        "orientation_control_rows": [list(row) for row in control_rows],
        "ground_witness_count": len(ground),
        "ground_witness_hash": G.solution_hash(ground),
        "candidate_witness_count": len(candidate),
        "candidate_witness_hash": G.solution_hash(candidate),
        "candidate_exact_match": candidate == ground,
        "candidate_planted_replayed": arm != "planted" or tuple(planted) in set(candidate),
        "candidate_cost": candidate_cost,
        "candidate_audit": audit,
        "orientation_control_witness_count": len(wrong),
        "orientation_control_witness_hash": G.solution_hash(wrong),
        "orientation_control_cost": wrong_cost,
        "orientation_control_audit": wrong_audit,
        "generic_triple_witness_count": len(triple),
        "generic_triple_witness_hash": G.solution_hash(triple),
        "generic_triple_exact_match": triple == ground,
        "generic_triple_planted_replayed": arm != "planted" or tuple(planted) in set(triple),
        "generic_triple_cost": triple_cost,
        "pair_sum": pair_cost,
        "pair_line_control": {
            key: value
            for key, value in pair_lines.items()
            if key not in ("incidences", "equal_groups")
        },
    }


def decide(cells):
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
    below_lines = len(oos) == 10 and all(
        cell["candidate_cost"]["rank_three_triples"]
        < cell["pair_line_control"]["line_point_visits"]
        for cell in oos
    )
    triple_dominated = bool(nonempty) and all(
        cell["candidate_cost"]["rank_three_triples"]
        > cell["pair_sum"]["pair_additions"]
        for cell in nonempty
    )
    if below_lines:
        decision = (
            "RESIDUAL_QUINTIC_LINE_SCAN_ADVANCE_BUT_TRIPLE_DOMINATED"
            if triple_dominated
            else "RESIDUAL_QUINTIC_COMPONENT_ADVANCE"
        )
    else:
        decision = "RESIDUAL_QUINTIC_NO_COMPONENT_ADVANCE"
    return decision, {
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
        "oos_below_pair_line_visits": sum(
            cell["candidate_cost"]["rank_three_triples"]
            < cell["pair_line_control"]["line_point_visits"]
            for cell in oos
        ),
        "all_nonempty_cells_triple_dominated": triple_dominated,
        "planted_candidate_replays": sum(cell["candidate_planted_replayed"] for cell in cells if cell["arm"] == "planted"),
        "planted_generic_triple_replays": sum(cell["generic_triple_planted_replayed"] for cell in cells if cell["arm"] == "planted"),
    }


def produce():
    cells = []
    for panel, p, a, b, sizes in FIXTURES:
        for n in sizes:
            for arm in ("fresh", "planted"):
                cells.append(solve_cell(panel, p, a, b, n, arm))
    decision, summary = decide(cells)
    return {
        "schema": SCHEMA,
        "protocol_id": PROTOCOL,
        "master_label": MASTER_LABEL,
        "master_seed_hex": MASTER_HEX,
        "cells": cells,
        "summary": summary,
        "decision": decision,
    }


def selftest():
    p = 31
    cost = new_cost()
    quotient, remainder = synthetic_division([2, 28, 1], 1, p, cost)
    assert quotient == [29, 1] and remainder == 0
    rows = [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0)]
    assert kernel_vector(rows, 7) == (0, 0, 0, 1)
    theta = (1, 2, 3, 4)
    target = (5, 6)
    cost = new_cost()
    avec, bvec, norm = norm_polynomial(theta, target, 31, 1, 1, cost)
    x, y = 7, 9
    if (y * y - (x**3 + x + 1)) % 31 == 0 and (eval_poly(avec, x, 31) + eval_poly(bvec, x, 31) * y) % 31 == 0:
        assert eval_poly(norm, x, 31) == 0
    print("residual quintic producer selftest: pass")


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
