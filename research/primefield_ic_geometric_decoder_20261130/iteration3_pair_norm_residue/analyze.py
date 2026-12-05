#!/usr/bin/env python3
"""Apply the frozen Protocol 003 decision rule to candidate JSONL output."""

import hashlib
import json
import math
import sys
from collections import defaultdict
from pathlib import Path


PANELS = {"F0": 65537, "F1": 786433, "F2": 2013265921}
SIZES = (8, 16, 32, 64)
TARGETS = ("fresh", "planted")


def fit_log2_slope(points):
    xs = [math.log2(x) for x, _ in points]
    ys = [math.log2(y) for _, y in points]
    xb = sum(xs) / len(xs)
    yb = sum(ys) / len(ys)
    return sum((x - xb) * (y - yb) for x, y in zip(xs, ys)) / sum(
        (x - xb) ** 2 for x in xs
    )


def expected_keys():
    return {(field, n, target) for field in PANELS for n in SIZES for target in TARGETS}


def analyze(rows, repeated_equal):
    keyed = {(row.get("field"), row.get("n"), row.get("target")): row for row in rows}
    grid_ok = len(rows) == 24 and len(keyed) == 24 and set(keyed) == expected_keys()
    exactness_ok = grid_ok and repeated_equal and all(
        row.get("zero_mismatches") == 0
        and row.get("geometry", {}).get("roundtrip") is True
        and row.get("geometry", {}).get("rank_repeat") is True
        and row.get("shuffled", {}).get("roundtrip") is True
        and row.get("shuffled", {}).get("rank_repeat") is True
        and row.get("character", {}).get("rank") == 1
        and row.get("character", {}).get("fourier_support") == 1
        and row.get("character", {}).get("roundtrip") is True
        and row.get("character", {}).get("rank_repeat") is True
        and (row.get("target") != "planted" or (
            row.get("planted_phi_zero") is True and row.get("planted_replay") is True
        ))
        for row in rows
    )

    slopes = {}
    if grid_ok:
        for field in PANELS:
            for target in TARGETS:
                slopes[f"{field}-{target}"] = fit_log2_slope([
                    (n, keyed[(field, n, target)]["geometry"]["fourier_support"])
                    for n in SIZES
                ])

    decision_cells = []
    if grid_ok:
        for field in PANELS:
            for target in TARGETS:
                for n in (32, 64):
                    row = keyed[(field, n, target)]
                    decision_cells.append({
                        "field": field,
                        "target": target,
                        "n": n,
                        "rank": row["geometry"]["rank"],
                        "rank_over_n": row["geometry"]["rank"] / n,
                        "fourier_support": row["geometry"]["fourier_support"],
                        "fourier_support_over_n2": row["geometry"]["fourier_support"] / (n * n),
                    })

    dense = exactness_ok and all(
        cell["rank_over_n"] >= 0.75
        and cell["fourier_support_over_n2"] >= 0.75
        for cell in decision_cells
    ) and all(value >= 1.75 for value in slopes.values())
    compact = exactness_ok and all(
        cell["rank"] <= 8 or cell["fourier_support"] <= 8 * cell["n"]
        for cell in decision_cells
    )
    if not exactness_ok:
        decision = "INVALID_EXPERIMENT"
    elif dense:
        decision = "PAIR_NORM_DENSE_STOP"
    elif compact:
        decision = "PAIR_NORM_COMPACT_FOLLOWUP"
    else:
        decision = "INCONCLUSIVE"

    aggregate = []
    groups = defaultdict(list)
    for row in rows:
        groups[(row.get("target"), row.get("n"))].append(row)
    for (target, n), cell in sorted(groups.items(), key=lambda item: (str(item[0][0]), int(item[0][1]))):
        aggregate.append({
            "target": target,
            "n": n,
            "cells": len(cell),
            "rank_min": min(row["geometry"]["rank"] for row in cell),
            "rank_max": max(row["geometry"]["rank"] for row in cell),
            "support_min": min(row["geometry"]["fourier_support"] for row in cell),
            "support_max": max(row["geometry"]["fourier_support"] for row in cell),
            "shuffled_rank_min": min(row["shuffled"]["rank"] for row in cell),
            "shuffled_rank_max": max(row["shuffled"]["rank"] for row in cell),
            "distinct_zeros": sum(row["distinct_zeros"] for row in cell),
            "diagonal_zeros": sum(row["diagonal_zeros"] for row in cell),
            "phi_evals": sum(row["phi_evals"] for row in cell),
            "norm_muls": sum(row["norm_muls"] for row in cell),
            "norm_invs": sum(row["norm_invs"] for row in cell),
        })
    return decision, grid_ok, exactness_ok, slopes, decision_cells, aggregate


def main():
    if len(sys.argv) != 4:
        raise SystemExit("usage: analyze.py RAW_A.jsonl RAW_B.jsonl SUMMARY.json")
    raw_a, raw_b, summary_path = map(Path, sys.argv[1:])
    rows = [json.loads(line) for line in raw_a.read_text().splitlines() if line.strip()]
    repeated_equal = raw_a.read_bytes() == raw_b.read_bytes()
    decision, grid_ok, exactness_ok, slopes, cells, aggregate = analyze(rows, repeated_equal)
    summary = {
        "schema": "primefield-ic-dickson-pair-norm-v1",
        "protocol": "003",
        "raw_file": raw_a.name,
        "raw_sha256": hashlib.sha256(raw_a.read_bytes()).hexdigest(),
        "repeat_file": raw_b.name,
        "repeat_sha256": hashlib.sha256(raw_b.read_bytes()).hexdigest(),
        "repeat_byte_identical": repeated_equal,
        "row_count": len(rows),
        "grid_ok": grid_ok,
        "candidate_exactness_fields_ok": exactness_ok,
        "decision": decision,
        "fourier_support_log2_slopes": slopes,
        "decision_cells": cells,
        "aggregate": aggregate,
    }
    summary_path.write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n")
    print(json.dumps({
        "decision": decision,
        "grid_ok": grid_ok,
        "candidate_exactness_fields_ok": exactness_ok,
        "repeat_byte_identical": repeated_equal,
        "fourier_support_log2_slopes": slopes,
        "decision_cells": cells,
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
