#!/usr/bin/env python3
"""Independent exact verifier for reciprocal-quartic Protocol 008."""

import argparse
import copy
import hashlib
import importlib.util
import itertools
import json
import math
import struct
import sys
from pathlib import Path

PROTOCOL = "PRIMEFIELD-IC-ELLIPTIC-NORMAL-RECIPROCAL-008"
SCHEMA = "primefield-ic-elliptic-normal-reciprocal/v1"
MASTER_LABEL = "isogeny-labs/crypto/primefield-ic/elliptic-normal-reciprocal/008/2026-11-30/v1"
SHUFFLE_DOMAIN = "elliptic-normal-reciprocal/shuffled-pairing/v1"


class Reject(Exception):
    pass


def require(condition, message):
    if not condition:
        raise Reject(message)


def geometry():
    path = (
        Path(__file__).parents[1]
        / "primefield_ic_elliptic_normal_secant_20261130"
        / "verify.py"
    )
    spec = importlib.util.spec_from_file_location("geometry004", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


G = geometry()


def multiply(left, right, p):
    out = [0] * (len(left) + len(right) - 1)
    for i, u in enumerate(left):
        for j, v in enumerate(right):
            out[i + j] = (out[i + j] + u * v) % p
    return out


def root_quartic(roots, p):
    out = [1]
    for root in roots:
        out = multiply(out, [(-root) % p, 1], p)
    return out


def norm(p, a, b, coeff):
    a0, a1, a2, b0 = coeff
    aa = multiply([a0, a1, a2], [a0, a1, a2], p) + [0]
    fbb = multiply([b, a, 0, 1], multiply([b0, 1], [b0, 1], p), p)
    return [(aa[i] - fbb[i]) % p for i in range(6)]


def inverse_sections(p, a, b, target, quartic):
    r, s = target
    k = [(-x) % p for x in multiply([(-r) % p, 1], quartic, p)]
    out = []
    inv2 = pow(2, -1, p)
    for a2 in range(p):
        b0 = (a2 * a2 - k[4]) * inv2 % p
        candidates = []
        if a2:
            a1 = (k[3] + b0 * b0 + a) * pow(2 * a2, -1, p) % p
            a0 = (k[2] - a1 * a1 + 2 * a * b0 + b) * pow(2 * a2, -1, p) % p
            candidates.append((a0, a1, a2, b0))
        elif k[3] == (-(b0 * b0 + a)) % p:
            for a1 in range(p):
                if a1 * a1 % p != (k[2] + 2 * a * b0 + b) % p:
                    continue
                if a1:
                    a0 = (
                        (k[1] + a * b0 * b0 + 2 * b * b0)
                        * pow(2 * a1, -1, p)
                        % p
                    )
                    candidates.append((a0, a1, 0, b0))
                else:
                    candidates.extend(
                        (a0, 0, 0, b0)
                        for a0 in range(p)
                        if a0 * a0 % p == (k[0] + b * b0 * b0) % p
                    )
        for coeff in candidates:
            a0, a1, a2c, b0c = coeff
            at_target = (
                a0 + a1 * r + a2c * r * r - s * (r + b0c)
            ) % p
            if norm(p, a, b, coeff) == k and at_target == 0:
                out.append(coeff)
    return sorted(set(out))


def recover_witness(p, a, target, base, roots, coeff):
    a0, a1, a2, b0 = coeff
    ids = []
    for root in roots:
        matches = []
        for i, (x, y) in enumerate(base):
            value = (a0 + a1 * x + a2 * x * x + (x + b0) * y) % p
            if x == root and value == 0:
                matches.append(i)
        if len(matches) != 1:
            return None
        ids.append(matches[0])
    ids.sort()
    if len({base[i][0] for i in ids}) != 4:
        return None
    if G.point_sum(base, ids, p, a) != target:
        return None
    return tuple(ids)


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
    pairs = []
    for x in sorted(mu):
        if x in seen:
            continue
        pair = tuple(sorted((x, pow(x, -1, p))))
        seen.update(pair)
        pairs.append(pair)
    return sorted(pairs), fixed


def shuffled_pairs(mu, p, n, arm):
    values = sorted(x for x in mu if pow(x, -1, p) != x)
    seed = child_seed(p, n, arm)
    rng = G.SplitMix64(seed)
    for i in range(len(values) - 1, 0, -1):
        j = rng.next() % (i + 1)
        values[i], values[j] = values[j], values[i]
    pairs = sorted(tuple(sorted(values[i : i + 2])) for i in range(0, len(values), 2))
    return pairs, seed


def evaluate(p, a, b, target, base, pairs, kind):
    found = {}
    quartic_rows = []
    certificates = []
    hits = 0
    for left, right in itertools.combinations(pairs, 2):
        roots = tuple(sorted(left + right))
        quartic = root_quartic(roots, p)
        sections = inverse_sections(p, a, b, target, quartic)
        hits += bool(sections)
        quartic_rows.append(
            {
                "pairs": [list(left), list(right)],
                "roots": list(roots),
                "quartic": quartic,
                "section_count": len(sections),
            }
        )
        for coeff in sections:
            ids = recover_witness(p, a, target, base, roots, coeff)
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
        "inverse_trials": len(quartic_rows) * p,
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
    total_recall = total_generic = total_false = 0
    control_recall = control_false = target_recall = control_target_recall = 0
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
        require(cell["base_points"] == len(base), "base point count")
        require(cell["base_x"] == len(valid_x), "base x count")
        mu = [x for x in range(1, p) if pow(x, n, p) == 1]
        pairs, fixed = inverse_orbits(mu, p)
        controls, pairing_seed = shuffled_pairs(mu, p, n, arm)
        require(cell["mu_size"] == len(mu), "mu size")
        require(cell["self_inverse"] == fixed, "fixed roots")
        require(cell["inverse_orbits"] == [list(pair) for pair in pairs], "pair mutation")
        require(cell["shuffled_pairs"] == [list(pair) for pair in controls], "control pairs")
        require(cell["shuffled_pairing_seed"] == pairing_seed, "control seed")
        require(cell["control_degenerate"] == (n == 5), "control degeneracy")
        distinct = set(controls) != set(pairs)
        require(cell["control_distinct"] == distinct, "control distinct flag")
        require(n == 5 or distinct, "accidental control equality")
        require(cell["complete_quartics"] == math.comb(len(mu), 4), "complete quartics")
        generic = G.generic_witnesses(base, target, p, a)
        require(cell["generic_count"] == len(generic), "generic count")
        require(cell["generic_hash"] == G.solution_hash(generic), "generic hash")
        candidate = evaluate(p, a, b, target, base, pairs, "inverse")
        control = evaluate(p, a, b, target, base, controls, "shuffled")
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
            require(cell[prefix + "_quartics"] == expected["quartics"], prefix + " quartics")
            require(
                cell[prefix + "_inverse_trials"] == expected["inverse_trials"],
                prefix + " inverse trials",
            )
            require(
                cell[prefix + "_representation_hits"] == expected["representation_hits"],
                prefix + " representation hits",
            )
            require(cell[count_key] == expected["candidate_count"], prefix + " count")
            require(cell[hash_key] == expected["candidate_hash"], prefix + " hash")
            require(cell[rows_key] == expected["quartic_rows"], prefix + " quartic mutation")
            require(cell[cert_key] == expected["certificates"], prefix + " certificate mutation")
        generic_set = set(generic)
        candidate_set = set(candidate["ids"])
        control_set = set(control["ids"])
        recalled = len(candidate_set & generic_set)
        false = len(candidate_set - generic_set)
        recalled_control = len(control_set & generic_set)
        false_control = len(control_set - generic_set)
        require(cell["recalled_witnesses"] == recalled, "candidate recall")
        require(cell["false_positives"] == false, "candidate false positives")
        require(cell["target_recalled"] == bool(recalled), "candidate target recall")
        require(
            cell["control_recalled_witnesses"] == recalled_control,
            "control recall",
        )
        require(cell["control_false_positives"] == false_control, "control false positives")
        require(
            cell["control_target_recalled"] == bool(recalled_control),
            "control target recall",
        )
        planted_tuple = tuple(planted)
        expected_plant = planted_tuple in candidate_set if arm == "planted" else None
        expected_control_plant = planted_tuple in control_set if arm == "planted" else None
        require(cell["planted_recalled"] == expected_plant, "planted recall")
        require(
            cell["control_planted_recalled"] == expected_control_plant,
            "control planted recall",
        )
        total_recall += recalled
        total_generic += len(generic)
        total_false += false
        control_recall += recalled_control
        control_false += false_control
        target_recall += bool(recalled)
        control_target_recall += bool(recalled_control)
    require(len(seen) == 12, "cell coverage")
    require(document["recalled_targets"] == target_recall, "aggregate targets")
    require(document["total_targets"] == 12, "aggregate target count")
    require(document["recalled_witnesses"] == total_recall, "aggregate recall")
    require(document["total_witnesses"] == total_generic, "aggregate witnesses")
    require(document["false_positives"] == total_false, "aggregate false positives")
    require(
        document["control_recalled_targets"] == control_target_recall,
        "aggregate control targets",
    )
    require(
        document["control_recalled_witnesses"] == control_recall,
        "aggregate control recall",
    )
    require(
        document["control_false_positives"] == control_false,
        "aggregate control false positives",
    )
    expected_decision = (
        "INVALID"
        if total_false or control_false
        else "RECIPROCAL_SECTOR_COVERAGE"
        if total_recall
        else "RECIPROCAL_SECTOR_EMPTY"
    )
    require(document["decision"] == expected_decision, "decision mutation")
    return {
        "cells": 12,
        "decision": expected_decision,
        "recalled_targets": target_recall,
        "recalled_witnesses": total_recall,
        "control_recalled_targets": control_target_recall,
        "control_recalled_witnesses": control_recall,
        "status": "VERIFIED",
    }


def mutation_suite(document):
    mutations = []

    def add(name, edit):
        trial = copy.deepcopy(document)
        edit(trial)
        mutations.append((name, trial))

    add("target", lambda data: data["cells"][0]["target"].__setitem__(0, 0))
    add(
        "pair",
        lambda data: data["cells"][0]["inverse_orbits"][0].__setitem__(0, 0),
    )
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
