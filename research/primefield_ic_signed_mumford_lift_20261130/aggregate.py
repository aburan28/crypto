#!/usr/bin/env python3
"""Canonical Protocol 017 panel aggregation."""

import argparse
import hashlib
import json
from pathlib import Path

PROTOCOL = "PRIMEFIELD-IC-SIGNED-MUMFORD-LIFT-017"
SCHEMA = "primefield-ic-signed-mumford-panel/v1"
CELLS = [(p, n, arm) for p in (31, 61, 101) for n in (5, 10)
         for arm in ("fresh", "planted")]


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_arm(directory, p, n, arm, chart, kind):
    stem = f"p{p}-n{n}-{arm}-{chart}-{kind}"
    exit_path = directory / f"{stem}.exit"
    json_path = directory / f"{stem}.json"
    partial_path = directory / f"{stem}.partial"
    status = int(exit_path.read_text().strip()) if exit_path.exists() else 255
    result = json.loads(json_path.read_text()) if status == 0 and json_path.exists() else None
    retained = json_path if json_path.exists() else partial_path
    return {
        "exit_status": status,
        "output_sha256": digest(retained) if retained.exists() else None,
        "result": result,
    }


def symbolic_proxy(result):
    if result is None:
        return None
    solver = result["solver"]
    return sum(solver["input_terms"]) + sum(solver["basis_terms"]) + solver["root_evaluations"]


def aggregate(directory, selected_cells=None):
    identities = selected_cells or CELLS
    cells = []
    incomplete = False
    invalid = False
    for p, n, arm in identities:
        arms = {}
        witness_rows = set()
        generic_hash = None
        for chart in ("main", "boundary"):
            for kind in ("candidate", "random"):
                key = f"{chart}_{kind}"
                record = load_arm(directory, p, n, arm, chart, kind)
                arms[key] = record
                incomplete |= record["exit_status"] != 0
                result = record["result"]
                if result is not None:
                    invalid |= not result["arm_is_subset"]
                    generic_hash = result["generic_witness_hash"]
                    if kind == "candidate":
                        witness_rows.update(tuple(row["ids"]) for row in result["certificates"])
        candidates_complete = all(arms[f"{chart}_candidate"]["result"] is not None
                                  for chart in ("main", "boundary"))
        union_hash = None
        if candidates_complete:
            encoded = sorted(",".join(map(str, sorted(row))) + "," for row in witness_rows)
            union_hash = hashlib.sha256("".join(row + "\n" for row in encoded).encode()).hexdigest()
            invalid |= union_hash != generic_hash
        cells.append({
            "p": p,
            "n": n,
            "arm": arm,
            "arms": arms,
            "candidate_union_count": len(witness_rows) if candidates_complete else None,
            "candidate_union_hash": union_hash,
            "generic_witness_hash": generic_hash,
            "candidate_symbolic_proxy": sum(
                symbolic_proxy(arms[f"{chart}_candidate"]["result"]) or 0
                for chart in ("main", "boundary")
            ) if candidates_complete else None,
        })
    if invalid:
        decision = "INVALID_EXPERIMENT"
    elif incomplete:
        decision = "SIGNED_MUMFORD_LIFT_INCOMPLETE"
    else:
        decision = "SIGNED_MUMFORD_EXACT_BUT_EXPANDED"
    return {
        "schema": SCHEMA,
        "protocol_id": PROTOCOL,
        "cells": cells,
        "summary": {
            "cells": len(cells),
            "arms": 4 * len(cells),
            "completed_arms": sum(record["exit_status"] == 0 for cell in cells
                                  for record in cell["arms"].values()),
            "candidate_witnesses": sum(cell["candidate_union_count"] or 0 for cell in cells),
        },
        "decision": decision,
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("directory")
    parser.add_argument("--development-p31-n5", action="store_true")
    args = parser.parse_args()
    selected = [(31, 5, arm) for arm in ("fresh", "planted")] if args.development_p31_n5 else None
    print(json.dumps(aggregate(Path(args.directory), selected), sort_keys=True, separators=(",", ":")))


if __name__ == "__main__":
    main()
