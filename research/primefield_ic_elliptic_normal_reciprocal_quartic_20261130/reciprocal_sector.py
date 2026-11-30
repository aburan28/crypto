#!/usr/bin/env python3
"""Producer for PRIMEFIELD-IC-ELLIPTIC-NORMAL-RECIPROCAL-008."""

import argparse
import hashlib
import importlib.util
import itertools
import json
import struct
from pathlib import Path

PROTOCOL = "PRIMEFIELD-IC-ELLIPTIC-NORMAL-RECIPROCAL-008"
SCHEMA = "primefield-ic-elliptic-normal-reciprocal/v1"
MASTER_LABEL = "isogeny-labs/crypto/primefield-ic/elliptic-normal-reciprocal/008/2026-11-30/v1"
SHUFFLE_DOMAIN = "elliptic-normal-reciprocal/shuffled-pairing/v1"


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


ROOT = Path(__file__).parents[1]
T = load(
    "tri005",
    ROOT / "primefield_ic_elliptic_normal_coefficient_solver_20261130"
    / "triangular_solver.py",
)
G = T.G


def child_seed(p, n, arm):
    message = (
        SHUFFLE_DOMAIN.encode()
        + b"\0"
        + MASTER_LABEL.encode()
        + struct.pack(">QQ", p, n)
        + arm.encode()
    )
    return int.from_bytes(hashlib.sha256(message).digest()[:8], "big")


def inverse_orbits(mu, p):
    fixed = sorted(x for x in mu if pow(x, -1, p) == x)
    seen = set(fixed)
    orbits = []
    for x in sorted(mu):
        if x in seen:
            continue
        pair = tuple(sorted((x, pow(x, -1, p))))
        seen.update(pair)
        orbits.append(pair)
    return sorted(orbits), fixed


def shuffled_pairs(mu, p, n, arm):
    values = sorted(x for x in mu if pow(x, -1, p) != x)
    seed = child_seed(p, n, arm)
    rng = G.SplitMix64(seed)
    for i in range(len(values) - 1, 0, -1):
        j = rng.next() % (i + 1)
        values[i], values[j] = values[j], values[i]
    pairs = sorted(tuple(sorted(values[i : i + 2])) for i in range(0, len(values), 2))
    return pairs, seed


def evaluate_pairing(p, a, b, target, base, pairs, kind):
    found = {}
    certificates = []
    inverse_trials = 0
    representation_hits = 0
    quartic_rows = []
    for left, right in itertools.combinations(pairs, 2):
        roots = tuple(sorted(left + right))
        quartic = T.root_quartic(roots, p)
        sections, trials = T.inverse_quartic(p, a, b, target, quartic)
        inverse_trials += trials
        representation_hits += bool(sections)
        quartic_rows.append(
            {
                "pairs": [list(left), list(right)],
                "roots": list(roots),
                "quartic": quartic,
                "section_count": len(sections),
            }
        )
        for coeff in sections:
            ids = T.recover_witness(p, a, b, target, base, roots, coeff)
            if ids is None or ids in found:
                continue
            found[ids] = coeff
            certificates.append(
                {
                    "kind": kind,
                    "pairs": [list(left), list(right)],
                    "roots": list(roots),
                    "quartic": quartic,
                    "coeff": list(coeff),
                    "ids": list(ids),
                }
            )
    ids = sorted(found)
    return {
        "quartics": len(quartic_rows),
        "inverse_trials": inverse_trials,
        "representation_hits": representation_hits,
        "candidate_count": len(ids),
        "candidate_hash": G.solution_hash(ids),
        "quartic_rows": quartic_rows,
        "certificates": sorted(certificates, key=lambda row: row["ids"]),
        "ids": ids,
    }


def solve(p, a, b, n, arm):
    base, valid_x = G.factor_base(p, a, b, n)
    target, planted, target_seed = G.derive_target(p, a, b, n, arm, base)
    mu = [x for x in range(1, p) if pow(x, n, p) == 1]
    orbits, fixed = inverse_orbits(mu, p)
    controls, pairing_seed = shuffled_pairs(mu, p, n, arm)
    control_degenerate = n == 5
    control_distinct = set(controls) != set(orbits)
    candidate = evaluate_pairing(p, a, b, target, base, orbits, "inverse")
    control = evaluate_pairing(p, a, b, target, base, controls, "shuffled")
    generic = G.generic_witnesses(base, target, p, a)
    generic_set = set(generic)
    candidate_set = set(candidate.pop("ids"))
    control_set = set(control.pop("ids"))
    recalled = len(candidate_set & generic_set)
    false_positives = len(candidate_set - generic_set)
    control_recalled = len(control_set & generic_set)
    control_false_positives = len(control_set - generic_set)
    planted_tuple = tuple(planted)
    return {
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
        "mu_size": len(mu),
        "self_inverse": fixed,
        "inverse_orbits": [list(pair) for pair in orbits],
        "shuffled_pairs": [list(pair) for pair in controls],
        "shuffled_pairing_seed": pairing_seed,
        "control_degenerate": control_degenerate,
        "control_distinct": control_distinct,
        "complete_quartics": len(list(itertools.combinations(mu, 4))),
        "generic_count": len(generic),
        "generic_hash": G.solution_hash(generic),
        "candidate_quartics": candidate["quartics"],
        "candidate_inverse_trials": candidate["inverse_trials"],
        "candidate_representation_hits": candidate["representation_hits"],
        "candidate_count": candidate["candidate_count"],
        "candidate_hash": candidate["candidate_hash"],
        "candidate_quartic_rows": candidate["quartic_rows"],
        "certificates": candidate["certificates"],
        "recalled_witnesses": recalled,
        "false_positives": false_positives,
        "target_recalled": bool(recalled),
        "planted_recalled": (planted_tuple in candidate_set if arm == "planted" else None),
        "control_quartics": control["quartics"],
        "control_inverse_trials": control["inverse_trials"],
        "control_representation_hits": control["representation_hits"],
        "control_candidate_count": control["candidate_count"],
        "control_candidate_hash": control["candidate_hash"],
        "control_quartic_rows": control["quartic_rows"],
        "control_certificates": control["certificates"],
        "control_recalled_witnesses": control_recalled,
        "control_false_positives": control_false_positives,
        "control_target_recalled": bool(control_recalled),
        "control_planted_recalled": (
            planted_tuple in control_set if arm == "planted" else None
        ),
    }


def selftest():
    mu = [1, 2, 4, 8, 16]
    pairs, fixed = inverse_orbits(mu, 31)
    assert fixed == [1]
    assert pairs == [(2, 16), (4, 8)]
    assert set(sum((list(pair) for pair in pairs), [])) == {2, 4, 8, 16}
    assert child_seed(31, 10, "fresh") == child_seed(31, 10, "fresh")
    print("reciprocal sector selftest: pass")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--selftest", action="store_true")
    args = parser.parse_args()
    if args.selftest:
        selftest()
        return
    cells = [
        solve(p, a, b, n, arm)
        for p, a, b in ((31, 5, 10), (61, 6, 29), (101, 8, 15))
        for n in (5, 10)
        for arm in ("fresh", "planted")
    ]
    recall = sum(cell["recalled_witnesses"] for cell in cells)
    false = sum(cell["false_positives"] for cell in cells)
    control_false = sum(cell["control_false_positives"] for cell in cells)
    custody = all(
        cell["control_degenerate"] or cell["control_distinct"] for cell in cells
    )
    decision = (
        "INVALID"
        if false or control_false or not custody
        else "RECIPROCAL_SECTOR_COVERAGE"
        if recall
        else "RECIPROCAL_SECTOR_EMPTY"
    )
    document = {
        "schema": SCHEMA,
        "protocol_id": PROTOCOL,
        "master_label": MASTER_LABEL,
        "cells": cells,
        "recalled_targets": sum(cell["target_recalled"] for cell in cells),
        "total_targets": len(cells),
        "recalled_witnesses": recall,
        "total_witnesses": sum(cell["generic_count"] for cell in cells),
        "false_positives": false,
        "control_recalled_targets": sum(
            cell["control_target_recalled"] for cell in cells
        ),
        "control_recalled_witnesses": sum(
            cell["control_recalled_witnesses"] for cell in cells
        ),
        "control_false_positives": control_false,
        "decision": decision,
    }
    print(json.dumps(document, sort_keys=True, separators=(",", ":")))


if __name__ == "__main__":
    main()
