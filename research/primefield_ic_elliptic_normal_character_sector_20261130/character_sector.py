#!/usr/bin/env python3
"""Producer for PRIMEFIELD-IC-ELLIPTIC-NORMAL-CHARACTER-009."""

import argparse
import importlib.util
import itertools
import json
import math
from pathlib import Path

PROTOCOL = "PRIMEFIELD-IC-ELLIPTIC-NORMAL-CHARACTER-009"
SCHEMA = "primefield-ic-elliptic-normal-character/v1"
MASTER_LABEL = "isogeny-labs/crypto/primefield-ic/elliptic-normal-character/009/2026-11-30/v1"
CONTROL_COSETS = {5: 1, 10: 2}
EXPECTED_COUNTS = {5: 1, 10: 22}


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


def prime_divisors(n):
    out = []
    divisor = 2
    while divisor * divisor <= n:
        if n % divisor == 0:
            out.append(divisor)
            while n % divisor == 0:
                n //= divisor
        divisor += 1
    if n > 1:
        out.append(n)
    return out


def primitive_root_of_order(p, n):
    for value in range(2, p):
        if pow(value, n, p) != 1:
            continue
        if all(pow(value, n // q, p) != 1 for q in prime_divisors(n)):
            return value
    raise ValueError("no element of requested order")


def generate_coset(n, coset):
    rows = []
    attempts = 0
    for i, j, k in itertools.combinations(range(n), 3):
        attempts += 1
        ell = (coset - i - j - k) % n
        if k < ell < n:
            rows.append((i, j, k, ell))
    return rows, attempts


def evaluate_coset(p, a, b, n, target, base, zeta, coset, kind):
    exponent_rows, attempts = generate_coset(n, coset)
    found = {}
    certificates = []
    quartic_rows = []
    inverse_trials = 0
    representation_hits = 0
    for exponents in exponent_rows:
        roots = tuple(sorted(pow(zeta, exponent, p) for exponent in exponents))
        quartic = T.root_quartic(roots, p)
        sections, trials = T.inverse_quartic(p, a, b, target, quartic)
        inverse_trials += trials
        representation_hits += bool(sections)
        quartic_rows.append(
            {
                "exponents": list(exponents),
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
                    "coset": coset,
                    "exponents": list(exponents),
                    "roots": list(roots),
                    "quartic": quartic,
                    "coeff": list(coeff),
                    "ids": list(ids),
                }
            )
    ids = sorted(found)
    return {
        "triple_attempts": attempts,
        "quartics": len(exponent_rows),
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
    zeta = primitive_root_of_order(p, n)
    candidate_coset = 0
    control_coset = CONTROL_COSETS[n]
    candidate = evaluate_coset(
        p, a, b, n, target, base, zeta, candidate_coset, "neutral"
    )
    control = evaluate_coset(
        p, a, b, n, target, base, zeta, control_coset, "nontrivial"
    )
    generic = G.generic_witnesses(base, target, p, a)
    generic_set = set(generic)
    candidate_set = set(candidate.pop("ids"))
    control_set = set(control.pop("ids"))
    candidate_recall = len(candidate_set & generic_set)
    control_recall = len(control_set & generic_set)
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
        "primitive_root": zeta,
        "candidate_coset": candidate_coset,
        "control_coset": control_coset,
        "complete_quartics": math.comb(n, 4),
        "generic_count": len(generic),
        "generic_hash": G.solution_hash(generic),
        "candidate_triple_attempts": candidate["triple_attempts"],
        "candidate_quartics": candidate["quartics"],
        "candidate_inverse_trials": candidate["inverse_trials"],
        "candidate_representation_hits": candidate["representation_hits"],
        "candidate_count": candidate["candidate_count"],
        "candidate_hash": candidate["candidate_hash"],
        "candidate_quartic_rows": candidate["quartic_rows"],
        "certificates": candidate["certificates"],
        "recalled_witnesses": candidate_recall,
        "false_positives": len(candidate_set - generic_set),
        "target_recalled": bool(candidate_recall),
        "planted_recalled": (
            planted_tuple in candidate_set if arm == "planted" else None
        ),
        "control_triple_attempts": control["triple_attempts"],
        "control_quartics": control["quartics"],
        "control_inverse_trials": control["inverse_trials"],
        "control_representation_hits": control["representation_hits"],
        "control_candidate_count": control["candidate_count"],
        "control_candidate_hash": control["candidate_hash"],
        "control_quartic_rows": control["quartic_rows"],
        "control_certificates": control["certificates"],
        "control_recalled_witnesses": control_recall,
        "control_false_positives": len(control_set - generic_set),
        "control_target_recalled": bool(control_recall),
        "control_planted_recalled": (
            planted_tuple in control_set if arm == "planted" else None
        ),
        "overlap_witnesses": len(candidate_set & control_set),
        "candidate_only_witnesses": len(candidate_set - control_set),
        "control_only_witnesses": len(control_set - candidate_set),
    }


def selftest():
    assert generate_coset(5, 0)[0] == [(1, 2, 3, 4)]
    assert len(generate_coset(5, 1)[0]) == 1
    assert len(generate_coset(10, 0)[0]) == 22
    assert len(generate_coset(10, 2)[0]) == 22
    assert primitive_root_of_order(31, 5) == 2
    assert primitive_root_of_order(31, 10) == 15
    print("character sector selftest: pass")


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
    control_recall = sum(cell["control_recalled_witnesses"] for cell in cells)
    false = sum(cell["false_positives"] for cell in cells)
    control_false = sum(cell["control_false_positives"] for cell in cells)
    custody = all(
        cell["candidate_quartics"] == EXPECTED_COUNTS[cell["n"]]
        and cell["control_quartics"] == EXPECTED_COUNTS[cell["n"]]
        and cell["candidate_coset"] != cell["control_coset"]
        for cell in cells
    )
    decision = (
        "INVALID"
        if false or control_false or not custody
        else "CHARACTER_NEUTRAL_SEPARATION"
        if recall > control_recall
        else "CHARACTER_NEUTRAL_COVERAGE"
        if recall
        else "CHARACTER_NEUTRAL_EMPTY"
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
        "control_recalled_witnesses": control_recall,
        "control_false_positives": control_false,
        "overlap_witnesses": sum(cell["overlap_witnesses"] for cell in cells),
        "candidate_only_witnesses": sum(
            cell["candidate_only_witnesses"] for cell in cells
        ),
        "control_only_witnesses": sum(
            cell["control_only_witnesses"] for cell in cells
        ),
        "decision": decision,
    }
    print(json.dumps(document, sort_keys=True, separators=(",", ":")))


if __name__ == "__main__":
    main()
