#!/usr/bin/env python3
"""Independent direct-enumeration verifier for Protocol 011."""

import argparse
import copy
import hashlib
import importlib.util
import itertools
import json
import struct
import sys
from fractions import Fraction
from pathlib import Path

PROTOCOL = "PRIMEFIELD-IC-ELLIPTIC-NORMAL-DUAL-PAIR-LINES-011"
SCHEMA = "primefield-ic-elliptic-normal-dual-pair-lines/v1"
MASTER_HEX = "e5882e6bafbc722b52488830b0ad5841448f0db26b8ee5c4b76ecae72ab1191b"
MASTER_LABEL = "isogeny-labs/crypto/primefield-ic/elliptic-normal-dual-pair-lines/011/2026-11-30/v1"
FIXTURES = (
    ("legacy", 31, 5, 10, (5, 10)),
    ("legacy", 61, 6, 29, (5, 10)),
    ("legacy", 101, 8, 15, (5, 10)),
    ("oos", 41, 1, 1, (20, 40)),
    ("oos", 181, 1, 1, (20,)),
    ("oos", 241, 1, 1, (20, 40)),
)
MASK64 = (1 << 64) - 1


class Reject(Exception):
    pass


def require(condition, message):
    if not condition:
        raise Reject(message)


def load_geometry():
    path = Path(__file__).parents[1] / "primefield_ic_elliptic_normal_secant_20261130" / "verify.py"
    spec = importlib.util.spec_from_file_location("independent_section004", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


G = load_geometry()


class SplitMix64:
    def __init__(self, seed):
        self.state = seed & MASK64

    def next(self):
        self.state = (self.state + 0x9E3779B97F4A7C15) & MASK64
        value = self.state
        value = ((value ^ (value >> 30)) * 0xBF58476D1CE4E5B9) & MASK64
        value = ((value ^ (value >> 27)) * 0x94D049BB133111EB) & MASK64
        return value ^ (value >> 31)


def stream_seed(domain, p, n, arm):
    raw = bytes.fromhex(MASTER_HEX) + domain.encode() + b"\0"
    raw += struct.pack(">QQ", p, n) + arm.encode()
    return int.from_bytes(hashlib.sha256(raw).digest()[:8], "big")


def projective(vector, p):
    vector = tuple(entry % p for entry in vector)
    pivot = next((entry for entry in vector if entry), None)
    require(pivot is not None, "zero projective vector")
    inverse = pow(pivot, -1, p)
    return tuple(entry * inverse % p for entry in vector)


def scalar_product(left, right, p):
    return sum(x * y for x, y in zip(left, right)) % p


def row_reduce(rows, p):
    matrix = [[entry % p for entry in row] for row in rows]
    pivots = []
    out = 0
    for column in range(4):
        source = next((i for i in range(out, len(matrix)) if matrix[i][column]), None)
        if source is None:
            continue
        matrix[out], matrix[source] = matrix[source], matrix[out]
        inverse = pow(matrix[out][column], -1, p)
        matrix[out] = [entry * inverse % p for entry in matrix[out]]
        for i in range(len(matrix)):
            if i == out or matrix[i][column] == 0:
                continue
            scale = matrix[i][column]
            matrix[i] = [
                (entry - scale * pivot_entry) % p
                for entry, pivot_entry in zip(matrix[i], matrix[out])
            ]
        pivots.append(column)
        out += 1
        if out == len(matrix):
            break
    return tuple(tuple(row) for row in matrix[:out]), tuple(pivots)


def kernel_generators(reduced, p):
    pivot_columns = [next(i for i, entry in enumerate(row) if entry) for row in reduced]
    free_columns = [i for i in range(4) if i not in pivot_columns]
    require(len(pivot_columns) == 2 and len(free_columns) == 2, "bad line rank")
    generators = []
    for free in free_columns:
        vector = [0, 0, 0, 0]
        vector[free] = 1
        for row_index in (1, 0):
            pivot = pivot_columns[row_index]
            vector[pivot] = -sum(
                reduced[row_index][j] * vector[j] for j in range(pivot + 1, 4)
            ) % p
        generators.append(tuple(vector))
    return generators


def enumerate_projective_line(reduced, p):
    left, right = kernel_generators(reduced, p)
    points = set()
    for parameter in range(p):
        points.add(projective([left[i] + parameter * right[i] for i in range(4)], p))
    points.add(projective(right, p))
    require(len(points) == p + 1, "line cardinality")
    require(all(not scalar_product(row, point, p) for row in reduced for point in points), "line soundness")
    return points


def section_row(point, target, p):
    x, y = point
    r, s = target
    return projective((x - r, x * x - r * r, s - y, s * r - x * y), p)


def label_count(mask, labels):
    return len({labels[i] for i in range(len(labels)) if mask & (1 << i)})


def locator(rows, labels, p):
    groups = {}
    for i, row in enumerate(rows):
        canonical = projective(row, p)
        groups[canonical] = groups.get(canonical, 0) | (1 << i)
    eligible = 0
    dependent = 0
    line_masks = {}
    for i, j in itertools.combinations(range(len(rows)), 2):
        if labels[i] == labels[j]:
            continue
        eligible += 1
        reduced, pivots = row_reduce((rows[i], rows[j]), p)
        if len(pivots) == 1:
            dependent += 1
            continue
        require(len(pivots) == 2, "pair rank")
        line_masks[reduced] = line_masks.get(reduced, 0) | (1 << i) | (1 << j)
    parameter_masks = {}
    for line, mask in line_masks.items():
        for theta in enumerate_projective_line(line, p):
            parameter_masks[theta] = parameter_masks.get(theta, 0) | mask
    incidences = []
    for theta, mask in parameter_masks.items():
        if label_count(mask, labels) < 4:
            continue
        full_mask = 0
        for i, row in enumerate(rows):
            if scalar_product(row, theta, p) == 0:
                full_mask |= 1 << i
        if label_count(full_mask, labels) >= 4:
            incidences.append((theta, full_mask))
    incidences.sort()
    metrics = {
        "distinct_rows": len(groups),
        "equal_row_groups_ge4": sum(label_count(mask, labels) >= 4 for mask in groups.values()),
        "eligible_pairs": eligible,
        "dependent_pairs": dependent,
        "independent_pairs": eligible - dependent,
        "unique_lines": len(line_masks),
        "line_point_visits": len(line_masks) * (p + 1),
        "unique_parameter_buckets": len(parameter_masks),
        "qualifying_parameter_buckets": len(incidences),
    }
    return metrics, incidences, groups


def direct_witnesses(base, target, p, a):
    found = []
    for chosen in itertools.combinations(range(len(base)), 4):
        if len({base[i][0] for i in chosen}) != 4:
            continue
        if G.point_sum(base, chosen, p, a) == target:
            found.append(chosen)
    return found


def recover(rows, labels, base, target, p, a, incidences, groups):
    found = set()
    hits = 0
    trials = 0
    fallback = set()
    for _, mask in incidences:
        ids = [i for i in range(len(rows)) if mask & (1 << i)]
        for chosen in itertools.combinations(ids, 4):
            if len({labels[i] for i in chosen}) != 4:
                continue
            trials += 1
            if G.point_sum(base, chosen, p, a) == target:
                found.add(chosen)
                hits += 1
    for mask in groups.values():
        if label_count(mask, labels) < 4:
            continue
        ids = [i for i in range(len(rows)) if mask & (1 << i)]
        for chosen in itertools.combinations(ids, 4):
            if len({labels[i] for i in chosen}) != 4:
                continue
            trials += 1
            if G.point_sum(base, chosen, p, a) == target:
                found.add(chosen)
                fallback.add(chosen)
                hits += 1
    return sorted(found), {
        "exact_replay_trials": trials,
        "exact_replay_hits": hits,
        "duplicate_recoveries": hits - len(found),
        "rank_one_fallback_witnesses": len(fallback),
    }


def pair_statistics(base, target, p, a):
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


def control_rows(p, n, arm, labels):
    row_seed = stream_seed("dual-pair-lines/random-rows/v1", p, n, arm)
    hidden_seed = stream_seed("dual-pair-lines/hidden-theta/v1", p, n, arm)
    row_rng = SplitMix64(row_seed)
    hidden = None
    positions = []
    if arm == "planted":
        hidden_rng = SplitMix64(hidden_seed)
        while hidden is None:
            candidate = [hidden_rng.next() % p for _ in range(4)]
            if any(candidate):
                hidden = projective(candidate, p)
        seen = set()
        for i, label in enumerate(labels):
            if label not in seen:
                positions.append(i)
                seen.add(label)
            if len(positions) == 4:
                break
    rows = [None] * len(labels)
    used = set()
    pivot = next((i for i, entry in enumerate(hidden or ()) if entry), None)
    for i in range(len(rows)):
        planted = i in positions
        while True:
            row = [row_rng.next() % p for _ in range(4)]
            if planted:
                row[pivot] = -sum(row[j] * hidden[j] for j in range(4) if j != pivot) * pow(hidden[pivot], -1, p) % p
            if not any(row):
                continue
            row = projective(row, p)
            if row in used:
                continue
            if hidden is not None and not planted and scalar_product(row, hidden, p) == 0:
                continue
            rows[i] = row
            used.add(row)
            break
    return rows, hidden, positions, row_seed, hidden_seed


def fraction(numerator, denominator):
    value = Fraction(numerator, denominator)
    return {"numerator": value.numerator, "denominator": value.denominator}


def witness_rank(rows, witnesses, p):
    return max((len(row_reduce([rows[i] for i in witness], p)[1]) for witness in witnesses), default=0)


def verify_cell(cell, fixture):
    panel, p, a, b, n, arm = fixture
    require((cell["panel"], cell["p"], cell["a"], cell["b"], cell["n"], cell["arm"]) == fixture, "cell identity")
    base, valid_x = G.factor_base(p, a, b, n)
    target, planted, target_seed = G.derive_target(p, a, b, n, arm, base)
    require(cell["target"] == list(target) and cell["target_seed"] == target_seed, "target")
    require(cell["planted_ids"] == planted, "planted ids")
    require(cell["base_points"] == len(base) and cell["base_x"] == len(valid_x), "base census")
    labels = [point[0] for point in base]
    rows = [section_row(point, target, p) for point in base]
    require(cell["point_rows"] == [list(row) for row in rows], "point row")
    truth = direct_witnesses(base, target, p, a)
    require(cell["ground_witness_count"] == len(truth), "ground count")
    require(cell["ground_witness_hash"] == G.solution_hash(truth), "ground hash")
    require(cell["pair_sum"] == pair_statistics(base, target, p, a), "pair statistics")
    metrics, incidences, groups = locator(rows, labels, p)
    require(cell["candidate"] == metrics, "candidate line metrics")
    recovered, recovery_metrics = recover(rows, labels, base, target, p, a, incidences, groups)
    require(cell["recovery"] == recovery_metrics, "recovery metrics")
    require(cell["recovered_witness_count"] == len(recovered), "recovered count")
    require(cell["recovered_witness_hash"] == G.solution_hash(recovered), "recovered hash")
    require(cell["exact_witness_match"] == (recovered == truth), "exact match")
    require(cell["witness_max_hyperplane_rank"] == witness_rank(rows, truth, p), "witness rank")
    require(cell["planted_replayed"] == (arm != "planted" or tuple(planted) in set(recovered)), "planted replay")
    sections = p**3 + p**2 + p + 1
    require(cell["complete_projective_sections"] == sections, "section count")
    require(cell["line_visits_to_sections"] == fraction(metrics["line_point_visits"], sections), "section ratio")
    require(cell["line_visits_to_generic_pairs"] == fraction(metrics["line_point_visits"], cell["pair_sum"]["pair_additions"]), "pair ratio")

    random_rows, hidden, positions, row_seed, hidden_seed = control_rows(p, n, arm, labels)
    control_metrics, control_incidences, _ = locator(random_rows, labels, p)
    control = cell["random_control"]
    require(control["row_seed"] == row_seed and control["hidden_seed"] == hidden_seed, "control seed")
    require(control["rows"] == [list(row) for row in random_rows], "control rows")
    require(control["hidden_theta"] == (list(hidden) if hidden is not None else None), "hidden theta")
    require(control["planted_positions"] == positions, "control positions")
    require(all(control[key] == value for key, value in control_metrics.items()), "control metrics")
    hidden_incidence = 0 if hidden is None else sum(scalar_product(row, hidden, p) == 0 for row in random_rows)
    hidden_recovered = hidden is None or any(theta == hidden for theta, _ in control_incidences)
    require(control["hidden_incidence"] == hidden_incidence, "hidden incidence")
    require(control["hidden_recovered"] == hidden_recovered, "hidden recovery")
    maximum = max((label_count(mask, labels) for _, mask in control_incidences), default=0)
    require(control["max_distinct_label_incidence"] == maximum, "control maximum")


def median(values):
    values = sorted(values)
    middle = len(values) // 2
    return values[middle] if len(values) % 2 else (values[middle - 1] + values[middle]) / 2


def expected_decision(cells):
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
    ratios = [Fraction(cell["line_visits_to_sections"]["numerator"], cell["line_visits_to_sections"]["denominator"]) for cell in oos]
    component = len(oos) == 10 and all(value < 1 for value in ratios) and median(ratios) <= Fraction(1, 4)
    decision = "DUAL_PAIR_LINE_EXACT_COMPONENT" if component else "DUAL_PAIR_LINE_NO_COMPONENT_ADVANCE"
    summary = {
        "cells": len(cells),
        "oos_cells": len(oos),
        "exact_match_cells": sum(cell["exact_witness_match"] for cell in cells),
        "planted_elliptic_replays": sum(cell["planted_replayed"] for cell in cells if cell["arm"] == "planted"),
        "planted_random_replays": sum(cell["random_control"]["hidden_recovered"] for cell in cells if cell["arm"] == "planted"),
        "oos_below_complete_sections": sum(value < 1 for value in ratios),
        "median_oos_line_visits_to_sections": fraction(median(ratios).numerator, median(ratios).denominator),
        "candidate_line_visits": sum(cell["candidate"]["line_point_visits"] for cell in cells),
        "generic_pair_additions": sum(cell["pair_sum"]["pair_additions"] for cell in cells),
        "witnesses": sum(cell["ground_witness_count"] for cell in cells),
    }
    return decision, summary


def verify_document(document):
    require(document.get("schema") == SCHEMA, "schema")
    require(document.get("protocol_id") == PROTOCOL, "protocol")
    require(document.get("master_label") == MASTER_LABEL, "master label")
    require(document.get("master_seed_hex") == MASTER_HEX, "master seed")
    fixtures = []
    for panel, p, a, b, sizes in FIXTURES:
        for n in sizes:
            for arm in ("fresh", "planted"):
                fixtures.append((panel, p, a, b, n, arm))
    require(len(document.get("cells", [])) == len(fixtures), "cell count")
    for cell, fixture in zip(document["cells"], fixtures):
        verify_cell(cell, fixture)
    decision, summary = expected_decision(document["cells"])
    require(document.get("decision") == decision, "decision")
    require(document.get("summary") == summary, "summary")
    return {"matched": True, "cells": len(fixtures), "decision": decision}


def mutation_suite(document):
    mutations = []
    cases = []
    mutated = copy.deepcopy(document)
    mutated["cells"][0]["target"][0] = (mutated["cells"][0]["target"][0] + 1) % mutated["cells"][0]["p"]
    cases.append(("target", mutated))
    mutated = copy.deepcopy(document)
    mutated["cells"][0]["point_rows"][0][0] = (mutated["cells"][0]["point_rows"][0][0] + 1) % mutated["cells"][0]["p"]
    cases.append(("point-row", mutated))
    mutated = copy.deepcopy(document)
    mutated["cells"][0]["recovered_witness_hash"] = "0" * 64
    cases.append(("witness-hash", mutated))
    mutated = copy.deepcopy(document)
    mutated["cells"][0]["candidate"]["unique_lines"] += 1
    cases.append(("line-count", mutated))
    mutated = copy.deepcopy(document)
    mutated["cells"][0]["candidate"]["line_point_visits"] += 1
    cases.append(("line-visits", mutated))
    planted_index = next(i for i, cell in enumerate(document["cells"]) if cell["arm"] == "planted")
    mutated = copy.deepcopy(document)
    mutated["cells"][planted_index]["random_control"]["hidden_theta"][0] ^= 1
    cases.append(("hidden-theta", mutated))
    mutated = copy.deepcopy(document)
    mutated["cells"][planted_index]["random_control"]["hidden_recovered"] = False
    cases.append(("hidden-recovery", mutated))
    mutated = copy.deepcopy(document)
    mutated["decision"] = "DUAL_PAIR_LINE_NO_COMPONENT_ADVANCE" if document["decision"] != "DUAL_PAIR_LINE_NO_COMPONENT_ADVANCE" else "DUAL_PAIR_LINE_EXACT_COMPONENT"
    cases.append(("decision", mutated))
    for name, candidate in cases:
        try:
            verify_document(candidate)
        except Reject:
            mutations.append(name)
        else:
            raise Reject(f"mutation accepted: {name}")
    return mutations


def selftest():
    reduced, pivots = row_reduce(((1, 0, 0, 0), (0, 1, 0, 0)), 7)
    require(len(pivots) == 2, "selftest rank")
    require(len(enumerate_projective_line(reduced, 7)) == 8, "selftest line")
    print("dual pair-line verifier selftest: pass")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--selftest", action="store_true")
    parser.add_argument("--mutations", action="store_true")
    parser.add_argument("result", nargs="?")
    args = parser.parse_args()
    if args.selftest:
        selftest()
        return
    require(args.result is not None, "result path")
    with open(args.result, encoding="utf-8") as handle:
        document = json.load(handle)
    receipt = verify_document(document)
    if args.mutations:
        receipt["mutations_rejected"] = mutation_suite(document)
    print(json.dumps(receipt, sort_keys=True, separators=(",", ":")))


if __name__ == "__main__":
    try:
        main()
    except (Reject, ValueError) as error:
        print(f"dual pair-line verifier error: {error}", file=sys.stderr)
        raise SystemExit(1)
