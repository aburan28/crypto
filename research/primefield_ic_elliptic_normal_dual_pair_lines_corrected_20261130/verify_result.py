#!/usr/bin/env python3
"""Independent direct-reconstruction verifier for frozen Protocol 012."""

import argparse
import copy
import hashlib
import importlib.util
import json
import struct
import sys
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
MASK64 = (1 << 64) - 1


class Reject(Exception):
    pass


def require(condition, message):
    if not condition:
        raise Reject(message)


def load_independent_core():
    path = Path(__file__).parents[1] / "primefield_ic_elliptic_normal_dual_pair_lines_20261130" / "verify_result.py"
    spec = importlib.util.spec_from_file_location("protocol011_independent_verifier", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


V = load_independent_core()
G = V.G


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


def corrected_section_row(point, target, p):
    x, y = point
    r, s = target
    return V.projective((x - r, x * x - r * r, y + s, x * y + r * s), p)


def control_section_row(point, target, p):
    x, y = point
    r, s = target
    return V.projective((x - r, x * x - r * r, s - y, r * s - x * y), p)


def independent_random_rows(p, n, arm, labels):
    row_seed = stream_seed("corrected-dual-pair-lines/random-rows/v1", p, n, arm)
    hidden_seed = stream_seed("corrected-dual-pair-lines/hidden-theta/v1", p, n, arm)
    rng = SplitMix64(row_seed)
    hidden = None
    positions = []
    if arm == "planted":
        hidden_rng = SplitMix64(hidden_seed)
        while hidden is None:
            candidate = [hidden_rng.next() % p for _ in range(4)]
            if any(candidate):
                hidden = V.projective(candidate, p)
        seen = set()
        for i, label in enumerate(labels):
            if label not in seen:
                positions.append(i)
                seen.add(label)
            if len(positions) == 4:
                break
        require(len(positions) == 4, "random control labels")

    rows = [None] * len(labels)
    used = set()
    pivot = next((i for i, entry in enumerate(hidden or ()) if entry), None)
    for i in range(len(rows)):
        planted = i in positions
        while True:
            row = [rng.next() % p for _ in range(4)]
            if planted:
                row[pivot] = -sum(
                    row[j] * hidden[j] for j in range(4) if j != pivot
                ) * pow(hidden[pivot], -1, p) % p
            if not any(row):
                continue
            row = V.projective(row, p)
            if row in used:
                continue
            if hidden is not None and not planted and V.scalar_product(row, hidden, p) == 0:
                continue
            rows[i] = row
            used.add(row)
            break
    return rows, hidden, positions, row_seed, hidden_seed


def fraction(numerator, denominator):
    value = Fraction(numerator, denominator)
    return {"numerator": value.numerator, "denominator": value.denominator}


def expected_fixture_sequence():
    return [
        (panel, p, a, b, n, arm)
        for panel, p, a, b, sizes in FIXTURES
        for n in sizes
        for arm in ("fresh", "planted")
    ]


def verify_cell(cell, fixture):
    panel, p, a, b, n, arm = fixture
    identity = (panel, p, a, b, n, arm)
    require(
        (cell["panel"], cell["p"], cell["a"], cell["b"], cell["n"], cell["arm"])
        == identity,
        "cell identity",
    )
    base, valid_x = G.factor_base(p, a, b, n)
    target, planted, target_seed = G.derive_target(p, a, b, n, arm, base)
    require(cell["target"] == list(target) and cell["target_seed"] == target_seed, "target")
    require(cell["planted_ids"] == planted, "planted source")
    require(cell["base_points"] == len(base) and cell["base_x"] == len(valid_x), "base census")
    labels = [point[0] for point in base]

    truth = V.direct_witnesses(base, target, p, a)
    require(cell["ground_witness_count"] == len(truth), "ground count")
    require(cell["ground_witness_hash"] == G.solution_hash(truth), "ground hash")
    require(cell["pair_sum"] == V.pair_statistics(base, target, p, a), "pair statistics")

    candidate_rows = [corrected_section_row(point, target, p) for point in base]
    require(cell["candidate_rows"] == [list(row) for row in candidate_rows], "corrected row")
    candidate_metrics, candidate_incidence, candidate_groups = V.locator(
        candidate_rows, labels, p
    )
    require(cell["candidate"] == candidate_metrics, "candidate metrics")
    recovered, recovery = V.recover(
        candidate_rows,
        labels,
        base,
        target,
        p,
        a,
        candidate_incidence,
        candidate_groups,
    )
    require(cell["candidate_recovery"] == recovery, "candidate recovery metrics")
    require(cell["recovered_witness_count"] == len(recovered), "candidate recovery count")
    require(cell["recovered_witness_hash"] == G.solution_hash(recovered), "candidate recovery hash")
    require(cell["exact_witness_match"] == (recovered == truth), "candidate exact set")
    require(
        cell["planted_replayed"] == (arm != "planted" or tuple(planted) in set(recovered)),
        "candidate planted replay",
    )
    require(
        cell["candidate_witness_max_rank"] == V.witness_rank(candidate_rows, truth, p),
        "candidate witness rank",
    )

    control_rows = [control_section_row(point, target, p) for point in base]
    require(
        cell["orientation_control_rows"] == [list(row) for row in control_rows],
        "orientation control row",
    )
    control_metrics, control_incidence, control_groups = V.locator(control_rows, labels, p)
    control_recovered, control_recovery = V.recover(
        control_rows,
        labels,
        base,
        target,
        p,
        a,
        control_incidence,
        control_groups,
    )
    orientation = cell["orientation_control"]
    for key, value in control_metrics.items():
        require(orientation[key] == value, "orientation control metrics")
    require(orientation["recovery"] == control_recovery, "orientation recovery metrics")
    require(orientation["recovered_witness_count"] == len(control_recovered), "orientation recovery count")
    require(orientation["recovered_witness_hash"] == G.solution_hash(control_recovered), "orientation recovery hash")
    require(orientation["witness_max_rank"] == V.witness_rank(control_rows, truth, p), "orientation witness rank")

    sections = p**3 + p**2 + p + 1
    require(cell["complete_projective_sections"] == sections, "section count")
    require(
        cell["line_visits_to_sections"]
        == fraction(candidate_metrics["line_point_visits"], sections),
        "section ratio",
    )
    require(
        cell["line_visits_to_generic_pairs"]
        == fraction(candidate_metrics["line_point_visits"], cell["pair_sum"]["pair_additions"]),
        "pair ratio",
    )

    random_rows, hidden, positions, row_seed, hidden_seed = independent_random_rows(
        p, n, arm, labels
    )
    random_metrics, random_incidence, _ = V.locator(random_rows, labels, p)
    random = cell["random_control"]
    require(random["row_seed"] == row_seed and random["hidden_seed"] == hidden_seed, "random seeds")
    require(random["rows"] == [list(row) for row in random_rows], "random rows")
    require(random["hidden_theta"] == (list(hidden) if hidden is not None else None), "hidden theta")
    require(random["planted_positions"] == positions, "random planted positions")
    for key, value in random_metrics.items():
        require(random[key] == value, "random metrics")
    incidence_count = 0 if hidden is None else sum(
        V.scalar_product(row, hidden, p) == 0 for row in random_rows
    )
    hidden_recovered = hidden is None or any(
        theta == hidden for theta, _ in random_incidence
    )
    require(random["hidden_incidence"] == incidence_count, "hidden incidence")
    require(random["hidden_recovered"] == hidden_recovered, "hidden recovery")
    maximum = max(
        (V.label_count(mask, labels) for _, mask in random_incidence), default=0
    )
    require(random["max_distinct_label_incidence"] == maximum, "random maximum")


def expected_decision(cells):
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
    nonempty = [cell for cell in cells if cell["ground_witness_count"] > 0]
    below = all(
        cell["candidate"]["line_point_visits"] < cell["complete_projective_sections"]
        for cell in oos
    )
    dominated = bool(nonempty) and all(
        cell["candidate"]["line_point_visits"] > cell["pair_sum"]["pair_additions"]
        for cell in nonempty
    )
    if len(oos) == 10 and below:
        decision = (
            "DUAL_PAIR_LINE_EXACT_BUT_PAIR_DOMINATED"
            if dominated
            else "DUAL_PAIR_LINE_COMPONENT_ADVANCE"
        )
    else:
        decision = "DUAL_PAIR_LINE_NO_COMPONENT_ADVANCE"
    summary = {
        "cells": len(cells),
        "oos_cells": len(oos),
        "nonempty_cells": len(nonempty),
        "exact_match_cells": sum(cell["exact_witness_match"] for cell in cells),
        "planted_elliptic_replays": sum(cell["planted_replayed"] for cell in cells if cell["arm"] == "planted"),
        "planted_random_replays": sum(cell["random_control"]["hidden_recovered"] for cell in cells if cell["arm"] == "planted"),
        "oos_below_complete_sections": sum(cell["candidate"]["line_point_visits"] < cell["complete_projective_sections"] for cell in oos),
        "candidate_line_visits": sum(cell["candidate"]["line_point_visits"] for cell in cells),
        "orientation_control_line_visits": sum(cell["orientation_control"]["line_point_visits"] for cell in cells),
        "generic_pair_additions": sum(cell["pair_sum"]["pair_additions"] for cell in cells),
        "witnesses": sum(cell["ground_witness_count"] for cell in cells),
        "candidate_recovered_witnesses": sum(cell["recovered_witness_count"] for cell in cells),
        "orientation_control_recovered_witnesses": sum(cell["orientation_control"]["recovered_witness_count"] for cell in cells),
        "all_nonempty_cells_pair_dominated": dominated,
    }
    return decision, summary


def verify_document(document):
    require(document["schema"] == SCHEMA, "schema")
    require(document["protocol_id"] == PROTOCOL, "protocol")
    require(document["master_label"] == MASTER_LABEL, "master label")
    require(document["master_seed_hex"] == MASTER_HEX, "master seed")
    fixtures = expected_fixture_sequence()
    require(len(document["cells"]) == len(fixtures) == 22, "cell count")
    for cell, fixture in zip(document["cells"], fixtures):
        verify_cell(cell, fixture)
    decision, summary = expected_decision(document["cells"])
    require(document["decision"] == decision, "decision")
    require(document["summary"] == summary, "summary")
    return decision, summary


def mutation_documents(document):
    def changed(name, update):
        candidate = copy.deepcopy(document)
        update(candidate)
        return name, candidate

    planted_index = next(
        i for i, cell in enumerate(document["cells"]) if cell["arm"] == "planted"
    )
    return [
        changed("target", lambda d: d["cells"][0]["target"].__setitem__(0, d["cells"][0]["target"][0] + 1)),
        changed("corrected_row", lambda d: d["cells"][0]["candidate_rows"][0].__setitem__(0, d["cells"][0]["candidate_rows"][0][0] + 1)),
        changed("orientation_control_row", lambda d: d["cells"][0]["orientation_control_rows"][0].__setitem__(0, d["cells"][0]["orientation_control_rows"][0][0] + 1)),
        changed("witness_hash", lambda d: d["cells"][0].__setitem__("ground_witness_hash", "00" * 32)),
        changed("candidate_line_count", lambda d: d["cells"][0]["candidate"].__setitem__("unique_lines", d["cells"][0]["candidate"]["unique_lines"] + 1)),
        changed("orientation_recovery_count", lambda d: d["cells"][0]["orientation_control"].__setitem__("recovered_witness_count", d["cells"][0]["orientation_control"]["recovered_witness_count"] + 1)),
        changed("random_planted_recovery", lambda d: d["cells"][planted_index]["random_control"].__setitem__("hidden_recovered", False)),
        changed("decision", lambda d: d.__setitem__("decision", "DUAL_PAIR_LINE_COMPONENT_ADVANCE")),
    ]


def verify_with_mutations(path):
    raw = Path(path).read_bytes()
    document = json.loads(raw)
    decision, summary = verify_document(document)
    mutations = []
    for name, mutated in mutation_documents(document):
        try:
            verify_document(mutated)
        except (Reject, KeyError, TypeError, ValueError, ZeroDivisionError) as error:
            mutations.append({"name": name, "rejected": True, "reason": str(error)})
        else:
            raise Reject(f"mutation accepted: {name}")
    return {
        "schema": "primefield-ic-independent-verification/v1",
        "protocol_id": PROTOCOL,
        "result_sha256": hashlib.sha256(raw).hexdigest(),
        "decision": decision,
        "cells_reconstructed": summary["cells"],
        "witnesses_reconstructed": summary["witnesses"],
        "candidate_recovered_witnesses": summary["candidate_recovered_witnesses"],
        "orientation_control_recovered_witnesses": summary["orientation_control_recovered_witnesses"],
        "mutations": mutations,
        "all_mutations_rejected": all(item["rejected"] for item in mutations),
        "verifier_boundary": "direct four-subset ground truth and independent row derivation; projective locator core reused only from the predecessor independent verifier, never from the Protocol-012 producer",
    }


def selftest():
    assert corrected_section_row((3, 4), (2, 5), 7) == V.projective((1, 5, 2, 1), 7)
    assert control_section_row((3, 4), (2, 5), 7) == V.section_row((3, 4), (2, 5), 7)
    labels = [1, 2, 3, 4, 5]
    rows, hidden, _, _, _ = independent_random_rows(7, 1, "planted", labels)
    _, incidences, _ = V.locator(rows, labels, 7)
    assert hidden is not None and any(theta == hidden for theta, _ in incidences)
    print("corrected dual pair-line independent verifier selftest: pass")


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
