#!/usr/bin/env python3
"""Independent exact verifier for character-sector Protocol 009."""

import argparse
import copy
import importlib.util
import itertools
import json
import math
import sys
from pathlib import Path

PROTOCOL = "PRIMEFIELD-IC-ELLIPTIC-NORMAL-CHARACTER-009"
SCHEMA = "primefield-ic-elliptic-normal-character/v1"
MASTER_LABEL = "isogeny-labs/crypto/primefield-ic/elliptic-normal-character/009/2026-11-30/v1"
CONTROL_COSETS = {5: 1, 10: 2}
EXPECTED_COUNTS = {5: 1, 10: 22}


class Reject(Exception):
    pass


def require(condition, message):
    if not condition:
        raise Reject(message)


def load_verifier():
    path = (
        Path(__file__).parents[1]
        / "primefield_ic_elliptic_normal_reciprocal_quartic_20261130"
        / "verify_result.py"
    )
    spec = importlib.util.spec_from_file_location("reciprocal008_verifier", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


V = load_verifier()
G = V.G


def prime_divisors(n):
    out = []
    candidate = 2
    while candidate * candidate <= n:
        if n % candidate == 0:
            out.append(candidate)
            while n % candidate == 0:
                n //= candidate
        candidate += 1
    if n > 1:
        out.append(n)
    return out


def primitive_root_of_order(p, n):
    for value in range(2, p):
        if pow(value, n, p) == 1 and all(
            pow(value, n // q, p) != 1 for q in prime_divisors(n)
        ):
            return value
    raise Reject("primitive root absent")


def generate_coset(n, coset):
    rows = []
    attempts = 0
    for i, j, k in itertools.combinations(range(n), 3):
        attempts += 1
        ell = (coset - i - j - k) % n
        if k < ell < n:
            rows.append((i, j, k, ell))
    return rows, attempts


def evaluate(p, a, b, n, target, base, zeta, coset, kind):
    exponent_rows, attempts = generate_coset(n, coset)
    found = {}
    quartic_rows = []
    certificates = []
    hits = 0
    for exponents in exponent_rows:
        roots = tuple(sorted(pow(zeta, exponent, p) for exponent in exponents))
        quartic = V.root_quartic(roots, p)
        sections = V.inverse_sections(p, a, b, target, quartic)
        hits += bool(sections)
        quartic_rows.append(
            {
                "exponents": list(exponents),
                "roots": list(roots),
                "quartic": quartic,
                "section_count": len(sections),
            }
        )
        for coeff in sections:
            ids = V.recover_witness(p, a, target, base, roots, coeff)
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
        "inverse_trials": len(exponent_rows) * p,
        "representation_hits": hits,
        "candidate_count": len(ids),
        "candidate_hash": G.solution_hash(ids),
        "quartic_rows": quartic_rows,
        "certificates": sorted(certificates, key=lambda row: row["ids"]),
        "ids": ids,
    }


def verify_document(document):
    require(document.get("schema") == SCHEMA, "schema")
    require(document.get("protocol_id") == PROTOCOL, "protocol")
    require(document.get("master_label") == MASTER_LABEL, "master label")
    cells = document.get("cells", [])
    require(len(cells) == 12, "cell count")
    seen = set()
    aggregate = {
        "recall": 0,
        "control_recall": 0,
        "false": 0,
        "control_false": 0,
        "targets": 0,
        "control_targets": 0,
        "generic": 0,
        "overlap": 0,
        "candidate_only": 0,
        "control_only": 0,
    }
    for cell in cells:
        p, a, b, n, arm = (cell[key] for key in ("p", "a", "b", "n", "arm"))
        identity = (p, n, arm)
        require(
            identity not in seen
            and (p, a, b) in ((31, 5, 10), (61, 6, 29), (101, 8, 15))
            and n in (5, 10)
            and arm in ("fresh", "planted"),
            "cell identity",
        )
        seen.add(identity)
        base, valid_x = G.factor_base(p, a, b, n)
        target, planted, target_seed = G.derive_target(p, a, b, n, arm, base)
        require(cell["target"] == list(target), "target mutation")
        require(cell["target_seed"] == target_seed, "target seed")
        require(cell["planted_ids"] == planted, "planted custody")
        require(cell["base_points"] == len(base), "base points")
        require(cell["base_x"] == len(valid_x), "base x")
        zeta = primitive_root_of_order(p, n)
        require(cell["primitive_root"] == zeta, "primitive root mutation")
        require(cell["candidate_coset"] == 0, "candidate coset mutation")
        require(cell["control_coset"] == CONTROL_COSETS[n], "control coset mutation")
        require(cell["complete_quartics"] == math.comb(n, 4), "complete quartics")
        generic = G.generic_witnesses(base, target, p, a)
        require(cell["generic_count"] == len(generic), "generic count")
        require(cell["generic_hash"] == G.solution_hash(generic), "generic hash")
        candidate = evaluate(p, a, b, n, target, base, zeta, 0, "neutral")
        control = evaluate(
            p, a, b, n, target, base, zeta, CONTROL_COSETS[n], "nontrivial"
        )
        require(candidate["quartics"] == EXPECTED_COUNTS[n], "candidate count custody")
        require(control["quartics"] == EXPECTED_COUNTS[n], "control count custody")
        for prefix, expected, cert_key, rows_key, count_key, hash_key in (
            (
                "candidate",
                candidate,
                "certificates",
                "candidate_quartic_rows",
                "candidate_count",
                "candidate_hash",
            ),
            (
                "control",
                control,
                "control_certificates",
                "control_quartic_rows",
                "control_candidate_count",
                "control_candidate_hash",
            ),
        ):
            require(
                cell[prefix + "_triple_attempts"] == expected["triple_attempts"],
                prefix + " triple attempts",
            )
            require(cell[prefix + "_quartics"] == expected["quartics"], prefix + " quartics")
            require(
                cell[prefix + "_inverse_trials"] == expected["inverse_trials"],
                prefix + " inverse trials",
            )
            require(
                cell[prefix + "_representation_hits"] == expected["representation_hits"],
                prefix + " representation hits",
            )
            require(cell[count_key] == expected["candidate_count"], prefix + " candidates")
            require(cell[hash_key] == expected["candidate_hash"], prefix + " hash")
            require(cell[rows_key] == expected["quartic_rows"], prefix + " quartic mutation")
            require(cell[cert_key] == expected["certificates"], prefix + " certificate mutation")
        generic_set = set(generic)
        candidate_set = set(candidate["ids"])
        control_set = set(control["ids"])
        recall = len(candidate_set & generic_set)
        control_recall = len(control_set & generic_set)
        false = len(candidate_set - generic_set)
        control_false = len(control_set - generic_set)
        overlap = len(candidate_set & control_set)
        candidate_only = len(candidate_set - control_set)
        control_only = len(control_set - candidate_set)
        require(cell["recalled_witnesses"] == recall, "candidate recall")
        require(cell["control_recalled_witnesses"] == control_recall, "control recall")
        require(cell["false_positives"] == false, "candidate false positives")
        require(cell["control_false_positives"] == control_false, "control false positives")
        require(cell["target_recalled"] == bool(recall), "candidate target recall")
        require(cell["control_target_recalled"] == bool(control_recall), "control target recall")
        require(cell["overlap_witnesses"] == overlap, "overlap")
        require(cell["candidate_only_witnesses"] == candidate_only, "candidate-only")
        require(cell["control_only_witnesses"] == control_only, "control-only")
        planted_tuple = tuple(planted)
        expected_plant = planted_tuple in candidate_set if arm == "planted" else None
        expected_control_plant = planted_tuple in control_set if arm == "planted" else None
        require(cell["planted_recalled"] == expected_plant, "planted recall")
        require(cell["control_planted_recalled"] == expected_control_plant, "control planted")
        aggregate["recall"] += recall
        aggregate["control_recall"] += control_recall
        aggregate["false"] += false
        aggregate["control_false"] += control_false
        aggregate["targets"] += bool(recall)
        aggregate["control_targets"] += bool(control_recall)
        aggregate["generic"] += len(generic)
        aggregate["overlap"] += overlap
        aggregate["candidate_only"] += candidate_only
        aggregate["control_only"] += control_only
    require(len(seen) == 12, "cell coverage")
    mapping = {
        "recalled_targets": "targets",
        "recalled_witnesses": "recall",
        "total_witnesses": "generic",
        "false_positives": "false",
        "control_recalled_targets": "control_targets",
        "control_recalled_witnesses": "control_recall",
        "control_false_positives": "control_false",
        "overlap_witnesses": "overlap",
        "candidate_only_witnesses": "candidate_only",
        "control_only_witnesses": "control_only",
    }
    for document_key, aggregate_key in mapping.items():
        require(document[document_key] == aggregate[aggregate_key], document_key)
    require(document["total_targets"] == 12, "total targets")
    expected_decision = (
        "INVALID"
        if aggregate["false"] or aggregate["control_false"]
        else "CHARACTER_NEUTRAL_SEPARATION"
        if aggregate["recall"] > aggregate["control_recall"]
        else "CHARACTER_NEUTRAL_COVERAGE"
        if aggregate["recall"]
        else "CHARACTER_NEUTRAL_EMPTY"
    )
    require(document["decision"] == expected_decision, "decision mutation")
    return {
        "cells": 12,
        "decision": expected_decision,
        "recalled_targets": aggregate["targets"],
        "recalled_witnesses": aggregate["recall"],
        "control_recalled_targets": aggregate["control_targets"],
        "control_recalled_witnesses": aggregate["control_recall"],
        "status": "VERIFIED",
    }


def mutation_suite(document):
    mutations = []

    def add(name, edit):
        trial = copy.deepcopy(document)
        edit(trial)
        mutations.append((name, trial))

    add("target", lambda data: data["cells"][0]["target"].__setitem__(0, 0))
    add("primitive_root", lambda data: data["cells"][0].__setitem__("primitive_root", 1))
    add("coset", lambda data: data["cells"][0].__setitem__("candidate_coset", 1))
    add(
        "quartic",
        lambda data: data["cells"][0]["candidate_quartic_rows"][0]["quartic"].__setitem__(0, 0),
    )
    cert_cell = next(i for i, cell in enumerate(document["cells"]) if cell["certificates"])
    add(
        "section",
        lambda data: data["cells"][cert_cell]["certificates"][0]["coeff"].__setitem__(0, 0),
    )
    add(
        "witness",
        lambda data: data["cells"][cert_cell]["certificates"][0]["ids"].__setitem__(0, 0),
    )
    add(
        "control_hash",
        lambda data: data["cells"][0].__setitem__("control_candidate_hash", "0" * 64),
    )
    add("decision", lambda data: data.__setitem__("decision", "INVALID"))
    rejected = []
    for name, trial in mutations:
        try:
            verify_document(trial)
        except Reject:
            rejected.append(name)
        else:
            raise Reject("mutation accepted: " + name)
    return rejected


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("result")
    parser.add_argument("--mutations", action="store_true")
    args = parser.parse_args()
    with open(args.result, "r", encoding="utf-8") as handle:
        document = json.load(handle)
    report = verify_document(document)
    if args.mutations:
        report["mutations_rejected"] = mutation_suite(document)
    print(json.dumps(report, sort_keys=True, separators=(",", ":")))


if __name__ == "__main__":
    try:
        main()
    except (Reject, KeyError, IndexError, TypeError, ValueError) as error:
        print("verification rejected: " + str(error), file=sys.stderr)
        sys.exit(1)
