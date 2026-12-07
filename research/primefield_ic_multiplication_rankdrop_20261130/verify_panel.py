#!/usr/bin/env python3
"""Independent panel and mutation verifier for Protocol 016."""

import argparse
import copy
import hashlib
import importlib.util
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
PROTOCOL = "PRIMEFIELD-IC-MULTIPLICATION-RANKDROP-QUOTIENT-016"


class Reject(Exception):
    pass


def require(value, message):
    if not value:
        raise Reject(message)


def load_cell_verifier():
    spec = importlib.util.spec_from_file_location("independent_cell_verifier", HERE / "verify_result.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


CELL = load_cell_verifier()


def expected_decision(document):
    invalid = False
    incomplete = False
    for cell in document["cells"]:
        q = cell["quotient"]
        r = cell["remainder"]
        incomplete |= q["exit_status"] != 0 or r["exit_status"] != 0
        if q["result"] is not None:
            try:
                CELL.verify_document(q["result"])
            except Exception:
                invalid = True
        if r["result"] is not None:
            result = r["result"]
            invalid |= result["p"] != cell["p"] or result["n"] != cell["n"] or result["arm"] != cell["arm"]
            invalid |= result["candidate_hash"] != result["generic_hash"]
    if invalid:
        return "INVALID_EXPERIMENT"
    if incomplete:
        return "RANKDROP_QUOTIENT_LIFT_INCOMPLETE"
    return "RANKDROP_EQUIVALENT_PRESENTATION_ONLY"


def verify(document):
    require(document["protocol_id"] == PROTOCOL, "protocol")
    require(len(document["cells"]) == 12, "cell count")
    identities = [(c["p"], c["n"], c["arm"]) for c in document["cells"]]
    expected = [(p, n, arm) for p in (31, 61, 101) for n in (5, 10)
                for arm in ("fresh", "planted")]
    require(identities == expected, "cell identities")
    decision = expected_decision(document)
    require(document["decision"] == decision, "decision")
    summary = document["summary"]
    require(summary["quotient_completed"] == sum(c["quotient"]["exit_status"] == 0 for c in document["cells"]),
            "quotient summary")
    require(summary["remainder_completed"] == sum(c["remainder"]["exit_status"] == 0 for c in document["cells"]),
            "remainder summary")
    return {"status": "pass", "cells": 12, "decision": decision}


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
    reject("summary", lambda d: d["summary"].__setitem__("quotient_completed", 99))
    complete = next((i for i, c in enumerate(document["cells"]) if c["quotient"]["result"]), None)
    if complete is not None:
        reject("cell_curve", lambda d: d["cells"][complete]["quotient"]["result"]["cell"].__setitem__("a", 0))
        reject("cell_hash", lambda d: d["cells"][complete]["quotient"]["result"].__setitem__(
            "candidate_witness_hash", "0" * 64))
    remainder = next((i for i, c in enumerate(document["cells"]) if c["remainder"]["result"]), None)
    if remainder is not None:
        reject("remainder_hash", lambda d: d["cells"][remainder]["remainder"]["result"].__setitem__(
            "candidate_hash", "0" * 64))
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

