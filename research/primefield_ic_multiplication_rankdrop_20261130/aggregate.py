#!/usr/bin/env python3
"""Canonical aggregation for Protocol 016 isolated cell processes."""

import argparse
import hashlib
import json
from pathlib import Path

PROTOCOL = "PRIMEFIELD-IC-MULTIPLICATION-RANKDROP-QUOTIENT-016"
SCHEMA = "primefield-ic-multiplication-rankdrop-panel/v1"
CELLS = [(p, n, arm) for p in (31, 61, 101) for n in (5, 10)
         for arm in ("fresh", "planted")]


def file_digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_arm(directory, prefix, p, n, arm):
    stem = f"{prefix}-p{p}-n{n}-{arm}"
    exit_path = directory / f"{stem}.exit"
    output_path = directory / f"{stem}.json"
    status = int(exit_path.read_text().strip()) if exit_path.exists() else 255
    result = json.loads(output_path.read_text()) if status == 0 and output_path.exists() else None
    return {
        "exit_status": status,
        "output_sha256": file_digest(output_path) if output_path.exists() else None,
        "result": result,
    }


def symbolic_proxy(result, candidate):
    if result is None:
        return None
    stats = result["candidate"] if candidate else result["stats"]
    return (sum(stats["input_terms"]) + sum(stats["basis_terms"])
            + stats["root_evaluations"])


def aggregate(directory):
    cells = []
    incomplete = False
    invalid = False
    for p, n, arm in CELLS:
        quotient = load_arm(directory, "quotient", p, n, arm)
        remainder = load_arm(directory, "remainder", p, n, arm)
        incomplete |= quotient["exit_status"] != 0 or remainder["exit_status"] != 0
        if quotient["result"] is not None:
            invalid |= not quotient["result"]["exact_match"]
            invalid |= not quotient["result"]["random_nullity_bridge_pass"]
        if remainder["result"] is not None:
            invalid |= remainder["result"]["candidate_hash"] != remainder["result"]["generic_hash"]
        cells.append({
            "p": p, "n": n, "arm": arm,
            "quotient": quotient,
            "remainder": remainder,
            "quotient_symbolic_proxy": symbolic_proxy(quotient["result"], True),
            "remainder_symbolic_proxy": symbolic_proxy(remainder["result"], False),
        })
    if invalid:
        decision = "INVALID_EXPERIMENT"
    elif incomplete:
        decision = "RANKDROP_QUOTIENT_LIFT_INCOMPLETE"
    else:
        decision = "RANKDROP_EQUIVALENT_PRESENTATION_ONLY"
    return {
        "schema": SCHEMA,
        "protocol_id": PROTOCOL,
        "cells": cells,
        "summary": {
            "cells": len(cells),
            "quotient_completed": sum(c["quotient"]["exit_status"] == 0 for c in cells),
            "remainder_completed": sum(c["remainder"]["exit_status"] == 0 for c in cells),
            "quotient_witnesses": sum(
                c["quotient"]["result"]["candidate_witness_count"]
                for c in cells if c["quotient"]["result"] is not None),
            "remainder_witnesses": sum(
                c["remainder"]["result"]["candidate_count"]
                for c in cells if c["remainder"]["result"] is not None),
        },
        "decision": decision,
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("directory")
    args = parser.parse_args()
    print(json.dumps(aggregate(Path(args.directory)), sort_keys=True, separators=(",", ":")))


if __name__ == "__main__":
    main()

