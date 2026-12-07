#!/usr/bin/env python3
"""Independent Protocol 017 panel verifier."""

import argparse
import copy
import importlib.util
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
PROTOCOL = "PRIMEFIELD-IC-SIGNED-MUMFORD-LIFT-017"


class Reject(Exception):
    pass


def require(value, message):
    if not value:
        raise Reject(message)


def load_arm_verifier():
    spec = importlib.util.spec_from_file_location("independent_signed_mumford_arm", HERE / "verify_arm.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


ARM = load_arm_verifier()


def expected_decision(document):
    invalid = False
    incomplete = False
    for cell in document["cells"]:
        rows = set()
        generic_hash = None
        candidates_complete = True
        for key, record in cell["arms"].items():
            incomplete |= record["exit_status"] != 0
            result = record["result"]
            if result is None:
                if key.endswith("_candidate"):
                    candidates_complete = False
                continue
            try:
                ARM.verify_document(result)
            except Exception:
                invalid = True
            generic_hash = result["generic_witness_hash"]
            if key.endswith("_candidate"):
                rows.update(tuple(certificate["ids"]) for certificate in result["certificates"])
        if candidates_complete:
            invalid |= ARM.BASE.solution_hash(sorted(rows)) != generic_hash
    if invalid:
        return "INVALID_EXPERIMENT"
    if incomplete:
        return "SIGNED_MUMFORD_LIFT_INCOMPLETE"
    return "SIGNED_MUMFORD_EXACT_BUT_EXPANDED"


def verify(document):
    require(document["protocol_id"] == PROTOCOL, "protocol")
    identities = [(cell["p"], cell["n"], cell["arm"]) for cell in document["cells"]]
    expected_full = [(p, n, arm) for p in (31, 61, 101) for n in (5, 10)
                     for arm in ("fresh", "planted")]
    expected_development = [(31, 5, "fresh"), (31, 5, "planted")]
    require(identities in (expected_full, expected_development), "cell identities")
    require(all(set(cell["arms"]) == {
        "main_candidate", "main_random", "boundary_candidate", "boundary_random"
    } for cell in document["cells"]), "arm identities")
    decision = expected_decision(document)
    require(document["decision"] == decision, "decision")
    require(document["summary"]["completed_arms"] == sum(
        record["exit_status"] == 0 for cell in document["cells"]
        for record in cell["arms"].values()), "summary")
    return {"status": "pass", "cells": len(document["cells"]), "decision": decision}


def mutation_suite(document):
    rejected = []

    def reject(name, mutate):
        trial = copy.deepcopy(document)
        mutate(trial)
        try:
            verify(trial)
        except Exception:
            rejected.append(name)
            return
        raise Reject("accepted mutation: " + name)

    reject("decision", lambda d: d.__setitem__("decision", "INVALID_EXPERIMENT"))
    reject("cell_removed", lambda d: d["cells"].pop())
    reject("summary", lambda d: d["summary"].__setitem__("completed_arms", 99))
    complete = next((record for cell in document["cells"] for record in cell["arms"].values()
                     if record["result"] is not None), None)
    if complete is not None:
        reject("arm_curve", lambda d: next(
            record for cell in d["cells"] for record in cell["arms"].values()
            if record["result"] is not None)["result"]["cell"].__setitem__("a", 0))
    return rejected


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("result")
    parser.add_argument("--mutations", action="store_true")
    args = parser.parse_args()
    document = json.loads(Path(args.result).read_text())
    receipt = verify(document)
    if args.mutations:
        receipt["mutations_rejected"] = mutation_suite(document)
    print(json.dumps(receipt, sort_keys=True, separators=(",", ":")))


if __name__ == "__main__":
    main()
