#!/usr/bin/env python3
"""Producer for frozen Protocol 012 corrected-sign projective pair-lines."""

import argparse
import hashlib
import importlib.util
import json
import struct
from fractions import Fraction
from pathlib import Path

PROTOCOL = "PRIMEFIELD-IC-ELLIPTIC-NORMAL-DUAL-PAIR-LINES-012"
SCHEMA = "primefield-ic-elliptic-normal-dual-pair-lines-corrected/v1"
MASTER_HEX = "247b60fb7db93ac51217d40665ad26a6272f9c13528156c08c972394a6ed124c"
MASTER_LABEL = "isogeny-labs/crypto/primefield-ic/elliptic-normal-dual-pair-lines-corrected/012/2026-11-30/v1"
FIXTURES = (
    ("legacy", 31, 5, 10, (5, 10)),
    ("legacy", 61, 6, 29, (5, 10)),
    ("legacy", 101, 8, 15, (5, 10)),
    ("oos", 41, 1, 1, (20, 40)),
    ("oos", 181, 1, 1, (20,)),
    ("oos", 241, 1, 1, (20, 40)),
)


def load_predecessor():
    path = Path(__file__).parents[1] / "primefield_ic_elliptic_normal_dual_pair_lines_20261130" / "dual_pair_lines.py"
    spec = importlib.util.spec_from_file_location("protocol011_pair_lines", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


P = load_predecessor()
G = P.G


def child_seed(domain, p, n, arm):
    payload = bytes.fromhex(MASTER_HEX) + domain.encode() + b"\0"
    payload += struct.pack(">QQ", p, n) + arm.encode()
    return int.from_bytes(hashlib.sha256(payload).digest()[:8], "big")


def corrected_row(point, target, p):
    """Eliminate A0 with F(-T)=0 for F=A0+A1*x+A2*x^2+(B0+B1*x)*y."""
    x, y = point
    r, s = target
    return P.canonical((x - r, x * x - r * r, y + s, x * y + r * s), p)


def wrong_orientation_row(point, target, p):
    """Frozen Protocol-011 F(T)=0 row, retained only as a control."""
    x, y = point
    r, s = target
    return P.canonical((x - r, x * x - r * r, s - y, r * s - x * y), p)


def random_rows(p, n, arm, labels):
    row_seed = child_seed("corrected-dual-pair-lines/random-rows/v1", p, n, arm)
    hidden_seed = child_seed("corrected-dual-pair-lines/hidden-theta/v1", p, n, arm)
    rng = P.SplitMix64(row_seed)
    hidden = None
    positions = []
    if arm == "planted":
        hidden_rng = P.SplitMix64(hidden_seed)
        while hidden is None:
            trial = tuple(hidden_rng.next() % p for _ in range(4))
            if any(trial):
                hidden = P.canonical(trial, p)
        seen = set()
        for i, label in enumerate(labels):
            if label not in seen:
                positions.append(i)
                seen.add(label)
            if len(positions) == 4:
                break
        if len(positions) != 4:
            raise ValueError("four random-control labels absent")

    rows = [None] * len(labels)
    used = set()
    pivot = next((i for i, value in enumerate(hidden or ()) if value), None)
    for i in range(len(rows)):
        planted = i in positions
        while True:
            trial = [rng.next() % p for _ in range(4)]
            if planted:
                trial[pivot] = -sum(
                    trial[j] * hidden[j] for j in range(4) if j != pivot
                ) * pow(hidden[pivot], -1, p) % p
            if not any(trial):
                continue
            row = P.canonical(trial, p)
            if row in used:
                continue
            if hidden is not None and not planted and P.dot(row, hidden, p) == 0:
                continue
            used.add(row)
            rows[i] = row
            break
    return rows, hidden, positions, row_seed, hidden_seed


def public_metrics(located):
    return {
        key: value
        for key, value in located.items()
        if key not in ("incidences", "equal_groups")
    }


def fraction_row(numerator, denominator):
    value = Fraction(numerator, denominator)
    return {"numerator": value.numerator, "denominator": value.denominator}


def solve_cell(panel, p, a, b, n, arm):
    if (4 * a**3 + 27 * b**2) % p == 0:
        raise ValueError("singular curve")
    base, valid_x = G.factor_base(p, a, b, n)
    target, planted, target_seed = G.derive_target(p, a, b, n, arm, base)
    if target is G.INF:
        raise ValueError("infinite target")
    labels = [point[0] for point in base]

    ground, pair_cost = P.pair_sum_control(base, target, p, a)
    if arm == "planted" and tuple(planted) not in set(ground):
        raise ValueError("planted source absent")

    rows = [corrected_row(point, target, p) for point in base]
    located = P.incidence_locator(rows, labels, p)
    recovered, recovery = P.recover_witnesses(
        rows, labels, base, target, p, a, located
    )

    wrong_rows = [wrong_orientation_row(point, target, p) for point in base]
    wrong_located = P.incidence_locator(wrong_rows, labels, p)
    wrong_recovered, wrong_recovery = P.recover_witnesses(
        wrong_rows, labels, base, target, p, a, wrong_located
    )

    control_rows, hidden, positions, row_seed, hidden_seed = random_rows(
        p, n, arm, labels
    )
    control = P.incidence_locator(control_rows, labels, p)
    hidden_incidence = 0 if hidden is None else sum(
        P.dot(row, hidden, p) == 0 for row in control_rows
    )
    hidden_recovered = hidden is None or any(
        theta == hidden for theta, _ in control["incidences"]
    )

    section_space = p**3 + p**2 + p + 1
    candidate_visits = located["line_point_visits"]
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
        "candidate_rows": [list(row) for row in rows],
        "orientation_control_rows": [list(row) for row in wrong_rows],
        "ground_witness_count": len(ground),
        "ground_witness_hash": G.solution_hash(ground),
        "pair_sum": pair_cost,
        "candidate": public_metrics(located),
        "candidate_recovery": recovery,
        "recovered_witness_count": len(recovered),
        "recovered_witness_hash": G.solution_hash(recovered),
        "exact_witness_match": recovered == ground,
        "planted_replayed": arm != "planted" or tuple(planted) in set(recovered),
        "candidate_witness_max_rank": P.witness_max_rank(rows, ground, p),
        "orientation_control": {
            **public_metrics(wrong_located),
            "recovery": wrong_recovery,
            "recovered_witness_count": len(wrong_recovered),
            "recovered_witness_hash": G.solution_hash(wrong_recovered),
            "witness_max_rank": P.witness_max_rank(wrong_rows, ground, p),
        },
        "complete_projective_sections": section_space,
        "line_visits_to_sections": fraction_row(candidate_visits, section_space),
        "line_visits_to_generic_pairs": fraction_row(
            candidate_visits, pair_cost["pair_additions"]
        ),
        "random_control": {
            "row_seed": row_seed,
            "hidden_seed": hidden_seed,
            "rows": [list(row) for row in control_rows],
            "hidden_theta": list(hidden) if hidden is not None else None,
            "planted_positions": positions,
            "hidden_incidence": hidden_incidence,
            "hidden_recovered": hidden_recovered,
            **public_metrics(control),
            "max_distinct_label_incidence": max(
                (P.distinct_labels(mask, labels) for _, mask in control["incidences"]),
                default=0,
            ),
        },
    }


def decide(cells):
    valid = all(
        cell["exact_witness_match"]
        and cell["candidate_witness_max_rank"] <= 3
        and cell["planted_replayed"]
        and cell["random_control"]["hidden_recovered"]
        for cell in cells
    )
    if not valid:
        return "INVALID_EXPERIMENT", {}
    oos = [cell for cell in cells if cell["panel"] == "oos"]
    below_sections = all(
        cell["candidate"]["line_point_visits"]
        < cell["complete_projective_sections"]
        for cell in oos
    )
    nonempty = [cell for cell in cells if cell["ground_witness_count"] > 0]
    pair_dominated = bool(nonempty) and all(
        cell["candidate"]["line_point_visits"] > cell["pair_sum"]["pair_additions"]
        for cell in nonempty
    )
    if len(oos) == 10 and below_sections:
        decision = (
            "DUAL_PAIR_LINE_EXACT_BUT_PAIR_DOMINATED"
            if pair_dominated
            else "DUAL_PAIR_LINE_COMPONENT_ADVANCE"
        )
    else:
        decision = "DUAL_PAIR_LINE_NO_COMPONENT_ADVANCE"
    return decision, {
        "cells": len(cells),
        "oos_cells": len(oos),
        "nonempty_cells": len(nonempty),
        "exact_match_cells": sum(cell["exact_witness_match"] for cell in cells),
        "planted_elliptic_replays": sum(
            cell["planted_replayed"] for cell in cells if cell["arm"] == "planted"
        ),
        "planted_random_replays": sum(
            cell["random_control"]["hidden_recovered"]
            for cell in cells
            if cell["arm"] == "planted"
        ),
        "oos_below_complete_sections": sum(
            cell["candidate"]["line_point_visits"]
            < cell["complete_projective_sections"]
            for cell in oos
        ),
        "candidate_line_visits": sum(
            cell["candidate"]["line_point_visits"] for cell in cells
        ),
        "orientation_control_line_visits": sum(
            cell["orientation_control"]["line_point_visits"] for cell in cells
        ),
        "generic_pair_additions": sum(
            cell["pair_sum"]["pair_additions"] for cell in cells
        ),
        "witnesses": sum(cell["ground_witness_count"] for cell in cells),
        "candidate_recovered_witnesses": sum(
            cell["recovered_witness_count"] for cell in cells
        ),
        "orientation_control_recovered_witnesses": sum(
            cell["orientation_control"]["recovered_witness_count"] for cell in cells
        ),
        "all_nonempty_cells_pair_dominated": pair_dominated,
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
    point = (3, 4)
    target = (2, 5)
    assert corrected_row(point, target, 7) == P.canonical((1, 5, 2, 1), 7)
    assert wrong_orientation_row(point, target, 7) == P.point_row(point, target, 7)
    labels = [1, 2, 3, 4, 5]
    rows, hidden, _, _, _ = random_rows(7, 1, "planted", labels)
    located = P.incidence_locator(rows, labels, 7)
    assert hidden is not None
    assert any(theta == hidden for theta, _ in located["incidences"])
    print("corrected dual pair-line producer selftest: pass")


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
