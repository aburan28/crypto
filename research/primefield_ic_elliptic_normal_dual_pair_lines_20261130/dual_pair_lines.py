#!/usr/bin/env python3
"""Producer for frozen Protocol 011 projective dual pair-lines."""

import argparse
import hashlib
import importlib.util
import itertools
import json
import struct
from fractions import Fraction
from pathlib import Path

PROTOCOL = "PRIMEFIELD-IC-ELLIPTIC-NORMAL-DUAL-PAIR-LINES-011"
SCHEMA = "primefield-ic-elliptic-normal-dual-pair-lines/v1"
MASTER_HEX = "e5882e6bafbc722b52488830b0ad5841448f0db26b8ee5c4b76ecae72ab1191b"
MASTER_LABEL = "isogeny-labs/crypto/primefield-ic/elliptic-normal-dual-pair-lines/011/2026-11-30/v1"
LEGACY = ((31, 5, 10, (5, 10)), (61, 6, 29, (5, 10)), (101, 8, 15, (5, 10)))
OOS = ((41, 1, 1, (20, 40)), (181, 1, 1, (20,)), (241, 1, 1, (20, 40)))
MASK64 = (1 << 64) - 1


def load_geometry():
    path = Path(__file__).parents[1] / "primefield_ic_elliptic_normal_secant_20261130" / "verify.py"
    spec = importlib.util.spec_from_file_location("section004", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


G = load_geometry()


class SplitMix64:
    def __init__(self, seed):
        self.x = seed & MASK64

    def next(self):
        self.x = (self.x + 0x9E3779B97F4A7C15) & MASK64
        z = self.x
        z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & MASK64
        z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & MASK64
        return z ^ (z >> 31)


def child_seed(domain, p, n, arm):
    payload = bytes.fromhex(MASTER_HEX) + domain.encode() + b"\0"
    payload += struct.pack(">QQ", p, n) + arm.encode()
    return int.from_bytes(hashlib.sha256(payload).digest()[:8], "big")


def canonical(vector, p):
    row = tuple(value % p for value in vector)
    for value in row:
        if value:
            inv = pow(value, -1, p)
            return tuple(entry * inv % p for entry in row)
    raise ValueError("zero projective vector")


def dot(left, right, p):
    return sum(x * y for x, y in zip(left, right)) % p


def rref(rows, p):
    matrix = [[value % p for value in row] for row in rows]
    pivots = []
    cursor = 0
    for column in range(4):
        pivot = next((i for i in range(cursor, len(matrix)) if matrix[i][column]), None)
        if pivot is None:
            continue
        matrix[cursor], matrix[pivot] = matrix[pivot], matrix[cursor]
        inv = pow(matrix[cursor][column], -1, p)
        matrix[cursor] = [value * inv % p for value in matrix[cursor]]
        for i in range(len(matrix)):
            if i != cursor and matrix[i][column]:
                scale = matrix[i][column]
                matrix[i] = [
                    (value - scale * base) % p
                    for value, base in zip(matrix[i], matrix[cursor])
                ]
        pivots.append(column)
        cursor += 1
        if cursor == len(matrix):
            break
    return tuple(tuple(row) for row in matrix[:cursor]), tuple(pivots)


def kernel_basis(line_key, p):
    pivots = []
    for row in line_key:
        pivots.append(next(i for i, value in enumerate(row) if value))
    free = [i for i in range(4) if i not in pivots]
    if len(pivots) != 2 or len(free) != 2:
        raise ValueError("pair line must have a two-dimensional kernel")
    basis = []
    for free_column in free:
        vector = [0] * 4
        vector[free_column] = 1
        for i in range(1, -1, -1):
            pivot = pivots[i]
            vector[pivot] = -sum(
                line_key[i][j] * vector[j] for j in range(pivot + 1, 4)
            ) % p
        basis.append(tuple(vector))
    return tuple(basis)


def line_points(line_key, p):
    left, right = kernel_basis(line_key, p)
    points = {
        canonical(tuple(left[i] + t * right[i] for i in range(4)), p)
        for t in range(p)
    }
    points.add(canonical(right, p))
    if len(points) != p + 1:
        raise ValueError("projective line cardinality")
    for theta in points:
        if any(dot(row, theta, p) for row in line_key):
            raise ValueError("line point outside kernel")
    return sorted(points)


def point_row(point, target, p):
    x, y = point
    r, s = target
    return canonical(
        ((x - r) % p, (x * x - r * r) % p, (s - y) % p, (s * r - x * y) % p),
        p,
    )


def distinct_labels(mask, labels):
    return len({labels[i] for i in range(len(labels)) if mask >> i & 1})


def ids_from_mask(mask, count):
    return [i for i in range(count) if mask >> i & 1]


def incidence_locator(rows, labels, p):
    if len(rows) != len(labels):
        raise ValueError("row/label length")
    equal_groups = {}
    for i, row in enumerate(rows):
        equal_groups.setdefault(canonical(row, p), 0)
        equal_groups[canonical(row, p)] |= 1 << i

    pair_count = 0
    dependent_pairs = 0
    lines = {}
    for i, j in itertools.combinations(range(len(rows)), 2):
        if labels[i] == labels[j]:
            continue
        pair_count += 1
        reduced, pivots = rref((rows[i], rows[j]), p)
        if len(pivots) == 1:
            dependent_pairs += 1
            continue
        if len(pivots) != 2:
            raise ValueError("pair rank")
        lines.setdefault(reduced, 0)
        lines[reduced] |= (1 << i) | (1 << j)

    buckets = {}
    for key, mask in lines.items():
        for theta in line_points(key, p):
            buckets[theta] = buckets.get(theta, 0) | mask

    qualifying = []
    for theta, mask in buckets.items():
        if distinct_labels(mask, labels) < 4:
            continue
        incident = [i for i, row in enumerate(rows) if dot(row, theta, p) == 0]
        incident_mask = sum(1 << i for i in incident)
        if distinct_labels(incident_mask, labels) >= 4:
            qualifying.append((theta, incident_mask))
    qualifying.sort()
    return {
        "distinct_rows": len(equal_groups),
        "equal_row_groups_ge4": sum(
            distinct_labels(mask, labels) >= 4 for mask in equal_groups.values()
        ),
        "eligible_pairs": pair_count,
        "dependent_pairs": dependent_pairs,
        "independent_pairs": pair_count - dependent_pairs,
        "unique_lines": len(lines),
        "line_point_visits": len(lines) * (p + 1),
        "unique_parameter_buckets": len(buckets),
        "qualifying_parameter_buckets": len(qualifying),
        "incidences": qualifying,
        "equal_groups": equal_groups,
    }


def recover_witnesses(rows, labels, base, target, p, a, located):
    found = set()
    hit_count = 0
    replay_trials = 0
    for _, mask in located["incidences"]:
        ids = ids_from_mask(mask, len(rows))
        for chosen in itertools.combinations(ids, 4):
            if len({labels[i] for i in chosen}) != 4:
                continue
            replay_trials += 1
            if G.point_sum(base, chosen, p, a) == target:
                found.add(tuple(chosen))
                hit_count += 1
    fallback = set()
    for mask in located["equal_groups"].values():
        if distinct_labels(mask, labels) < 4:
            continue
        ids = ids_from_mask(mask, len(rows))
        for chosen in itertools.combinations(ids, 4):
            if len({labels[i] for i in chosen}) != 4:
                continue
            replay_trials += 1
            if G.point_sum(base, chosen, p, a) == target:
                fallback.add(tuple(chosen))
                found.add(tuple(chosen))
                hit_count += 1
    return sorted(found), {
        "exact_replay_trials": replay_trials,
        "exact_replay_hits": hit_count,
        "duplicate_recoveries": hit_count - len(found),
        "rank_one_fallback_witnesses": len(fallback),
    }


def pair_sum_control(base, target, p, a):
    table = {}
    pair_count = 0
    for i, j in itertools.combinations(range(len(base)), 2):
        if base[i][0] == base[j][0]:
            continue
        pair_count += 1
        value = G.add_points(base[i], base[j], p, a)
        table.setdefault(value, []).append((i, j))
    found = set()
    joins = 0
    for value, lefts in table.items():
        negative = G.INF if value is G.INF else (value[0], (-value[1]) % p)
        need = G.add_points(target, negative, p, a)
        for left in lefts:
            for right in table.get(need, ()):
                joins += 1
                chosen = tuple(sorted(left + right))
                if len(chosen) == 4 and len({base[i][0] for i in chosen}) == 4:
                    found.add(chosen)
    return sorted(found), {
        "pair_additions": pair_count,
        "table_keys": len(table),
        "complement_additions": len(table),
        "join_trials": joins,
    }


def random_projective_rows(p, n, arm, labels):
    row_seed = child_seed("dual-pair-lines/random-rows/v1", p, n, arm)
    hidden_seed = child_seed("dual-pair-lines/hidden-theta/v1", p, n, arm)
    rng = SplitMix64(row_seed)
    hidden = None
    planted_positions = []
    if arm == "planted":
        hidden_rng = SplitMix64(hidden_seed)
        while hidden is None:
            trial = tuple(hidden_rng.next() % p for _ in range(4))
            if any(trial):
                hidden = canonical(trial, p)
        seen_labels = set()
        for i, label in enumerate(labels):
            if label not in seen_labels:
                planted_positions.append(i)
                seen_labels.add(label)
            if len(planted_positions) == 4:
                break
        if len(planted_positions) != 4:
            raise ValueError("four control labels absent")

    rows = [None] * len(labels)
    used = set()
    pivot = next((i for i, value in enumerate(hidden or ()) if value), None)
    for i in range(len(rows)):
        planted = i in planted_positions
        while True:
            trial = [rng.next() % p for _ in range(4)]
            if planted:
                trial[pivot] = -sum(
                    trial[j] * hidden[j] for j in range(4) if j != pivot
                ) * pow(hidden[pivot], -1, p) % p
            if not any(trial):
                continue
            row = canonical(trial, p)
            if row in used:
                continue
            if hidden is not None and not planted and dot(row, hidden, p) == 0:
                continue
            used.add(row)
            rows[i] = row
            break
    return rows, hidden, planted_positions, row_seed, hidden_seed


def fraction_row(value):
    value = Fraction(value)
    return {"numerator": value.numerator, "denominator": value.denominator}


def median(values):
    values = sorted(Fraction(value) for value in values)
    middle = len(values) // 2
    if len(values) % 2:
        return values[middle]
    return (values[middle - 1] + values[middle]) / 2


def witness_max_rank(rows, witnesses, p):
    maximum = 0
    for witness in witnesses:
        _, pivots = rref([rows[i] for i in witness], p)
        maximum = max(maximum, len(pivots))
    return maximum


def solve_cell(panel, p, a, b, n, arm):
    if (4 * a**3 + 27 * b**2) % p == 0:
        raise ValueError("singular curve")
    base, valid_x = G.factor_base(p, a, b, n)
    target, planted, target_seed = G.derive_target(p, a, b, n, arm, base)
    if target is G.INF:
        raise ValueError("infinite target")
    labels = [point[0] for point in base]
    rows = [point_row(point, target, p) for point in base]
    ground, pair_cost = pair_sum_control(base, target, p, a)
    if arm == "planted" and tuple(planted) not in set(ground):
        raise ValueError("planted source absent")

    located = incidence_locator(rows, labels, p)
    recovered, recovery_cost = recover_witnesses(rows, labels, base, target, p, a, located)
    exact_match = recovered == ground

    control_rows, hidden, planted_positions, row_seed, hidden_seed = random_projective_rows(
        p, n, arm, labels
    )
    control = incidence_locator(control_rows, labels, p)
    hidden_incidence = 0
    if hidden is not None:
        hidden_incidence = sum(dot(row, hidden, p) == 0 for row in control_rows)
    hidden_recovered = hidden is None or any(theta == hidden for theta, _ in control["incidences"])

    section_space = p**3 + p**2 + p + 1
    line_ratio = Fraction(located["line_point_visits"], section_space)
    pair_ratio = Fraction(located["line_point_visits"], pair_cost["pair_additions"])
    result = {
        "panel": panel,
        "p": p,
        "a": a,
        "b": b,
        "n": n,
        "arm": arm,
        "target": list(target),
        "target_seed": target_seed,
        "planted_ids": planted,
        "planted_replayed": arm != "planted" or tuple(planted) in set(recovered),
        "base_points": len(base),
        "base_x": len(valid_x),
        "point_rows": [list(row) for row in rows],
        "ground_witness_count": len(ground),
        "ground_witness_hash": G.solution_hash(ground),
        "recovered_witness_count": len(recovered),
        "recovered_witness_hash": G.solution_hash(recovered),
        "exact_witness_match": exact_match,
        "witness_max_hyperplane_rank": witness_max_rank(rows, ground, p),
        "pair_sum": pair_cost,
        "candidate": {
            key: value for key, value in located.items() if key not in ("incidences", "equal_groups")
        },
        "recovery": recovery_cost,
        "complete_projective_sections": section_space,
        "line_visits_to_sections": fraction_row(line_ratio),
        "line_visits_to_generic_pairs": fraction_row(pair_ratio),
        "random_control": {
            "row_seed": row_seed,
            "hidden_seed": hidden_seed,
            "rows": [list(row) for row in control_rows],
            "hidden_theta": list(hidden) if hidden is not None else None,
            "planted_positions": planted_positions,
            "hidden_incidence": hidden_incidence,
            "hidden_recovered": hidden_recovered,
            **{
                key: value
                for key, value in control.items()
                if key not in ("incidences", "equal_groups")
            },
            "max_distinct_label_incidence": max(
                (distinct_labels(mask, labels) for _, mask in control["incidences"]),
                default=0,
            ),
        },
    }
    return result


def decide(cells):
    valid = all(
        cell["exact_witness_match"]
        and cell["witness_max_hyperplane_rank"] <= 3
        and cell["planted_replayed"]
        and cell["random_control"]["hidden_recovered"]
        for cell in cells
    )
    if not valid:
        return "INVALID_EXPERIMENT", {}
    oos = [cell for cell in cells if cell["panel"] == "oos"]
    ratios = [
        Fraction(
            cell["line_visits_to_sections"]["numerator"],
            cell["line_visits_to_sections"]["denominator"],
        )
        for cell in oos
    ]
    component = (
        len(oos) == 10
        and all(ratio < 1 for ratio in ratios)
        and median(ratios) <= Fraction(1, 4)
    )
    decision = (
        "DUAL_PAIR_LINE_EXACT_COMPONENT"
        if component
        else "DUAL_PAIR_LINE_NO_COMPONENT_ADVANCE"
    )
    return decision, {
        "cells": len(cells),
        "oos_cells": len(oos),
        "exact_match_cells": sum(cell["exact_witness_match"] for cell in cells),
        "planted_elliptic_replays": sum(
            cell["planted_replayed"] for cell in cells if cell["arm"] == "planted"
        ),
        "planted_random_replays": sum(
            cell["random_control"]["hidden_recovered"]
            for cell in cells
            if cell["arm"] == "planted"
        ),
        "oos_below_complete_sections": sum(ratio < 1 for ratio in ratios),
        "median_oos_line_visits_to_sections": fraction_row(median(ratios)),
        "candidate_line_visits": sum(cell["candidate"]["line_point_visits"] for cell in cells),
        "generic_pair_additions": sum(cell["pair_sum"]["pair_additions"] for cell in cells),
        "witnesses": sum(cell["ground_witness_count"] for cell in cells),
    }


def produce():
    cells = []
    for panel, fixtures in (("legacy", LEGACY), ("oos", OOS)):
        for p, a, b, sizes in fixtures:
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
    p = 7
    rows = [(1, 0, 0, 0), (0, 1, 0, 0)]
    key, pivots = rref(rows, p)
    assert len(pivots) == 2
    assert len(line_points(key, p)) == p + 1
    assert canonical((2, 4, 0, 0), p) == (1, 2, 0, 0)
    labels = [1, 2, 3, 4, 5]
    control_rows, hidden, _, _, _ = random_projective_rows(p, 1, "planted", labels)
    located = incidence_locator(control_rows, labels, p)
    assert hidden is not None
    assert any(theta == hidden for theta, _ in located["incidences"])
    print("dual pair-line producer selftest: pass")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--selftest", action="store_true")
    args = parser.parse_args()
    if args.selftest:
        selftest()
        return
    print(json.dumps(produce(), sort_keys=True, separators=(",", ":")))


if __name__ == "__main__":
    main()
