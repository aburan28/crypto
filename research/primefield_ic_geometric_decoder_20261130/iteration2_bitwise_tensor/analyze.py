#!/usr/bin/env python3
import hashlib
import json
import math
import statistics
import sys
from collections import defaultdict
from pathlib import Path


def median(values):
    return statistics.median(values)


def key(row):
    return row["field"], row["d"], row["target"], row["sign1"], row["sign2"]


def decision(rows, predecessor):
    natural = [r for r in rows if r["arm"] == "natural"]
    rank1 = [r for r in rows if r["arm"] == "rank1"]
    old = {key(r): r for r in predecessor if r.get("control") == "geometry"}
    predecessor_ok = len(old) == len(natural) == 96
    fields = [("rank", "pre_rank"), ("disp_h", "pre_disp_h"), ("disp_t", "pre_disp_t"),
              ("fourier_support", "pre_fourier_support"), ("roundtrip", "pre_roundtrip"),
              ("rank_repeat", "pre_rank_repeat"), ("zeros", "zeros"),
              ("baseline_hits", "baseline_hits"), ("mismatches", "mismatches"),
              ("replay_failures", "replay_failures"), ("witness_count", "witness_count")]
    for row in natural:
        prior = old.get(key(row))
        predecessor_ok = predecessor_ok and prior is not None
        if prior is not None:
            predecessor_ok = predecessor_ok and all(prior[a] == row[b] for a, b in fields)
    instrument_ok = (
        len(rows) == 384
        and predecessor_ok
        and all(r["rank_repeat"] for r in rows)
        and all(all(x == 1 for x in r["ranks"]) for r in rank1)
        and all(r["mismatches"] == r["replay_failures"] == 0
                and r["zeros"] == r["baseline_hits"] == r["witness_count"] for r in natural)
    )
    selected = [r for r in natural if r["d"] in (32, 64)]
    advance = instrument_ok and all(r["max_rank"] <= 8 and r["parameters"] <= 256 * int(math.log2(r["d"]))
                                    for r in selected)
    ratio_cells = {}
    for target in ("fresh", "planted"):
        for d in (32, 64):
            geo = [r["max_rank"] for r in natural if r["target"] == target and r["d"] == d]
            shuf = [r["max_rank"] for r in rows if r["arm"] == "shuffled"
                    and r["target"] == target and r["d"] == d]
            ratio_cells[f"{target}-d{d}"] = median(geo) / median(shuf)
            advance = advance and median(geo) <= 0.9 * median(shuf)
    stop_cells = {}
    dense = instrument_ok
    for target in ("fresh", "planted"):
        for d in (32, 64):
            cell = [r for r in natural if r["target"] == target and r["d"] == d]
            value = median([r["max_rank"] / r["max_capacity"] for r in cell])
            stop_cells[f"{target}-d{d}"] = value
            dense = dense and value >= 0.75
    gray_selected = [r for r in rows if r["arm"] == "gray" and r["d"] in (32, 64)]
    gray_motivates = instrument_ok and all(r["max_rank"] <= 8 for r in gray_selected)
    if not instrument_ok:
        verdict = "TENSOR_INSTRUMENT_FAILURE"
    elif advance:
        verdict = "TENSOR_ADVANCE"
    elif dense:
        verdict = "TENSOR_DENSE_STOP"
    else:
        verdict = "TENSOR_INCONCLUSIVE"
    return verdict, instrument_ok, predecessor_ok, gray_motivates, ratio_cells, stop_cells


def main():
    if len(sys.argv) != 4:
        raise SystemExit("usage: analyze.py RAW2.jsonl RAW1.jsonl SUMMARY.json")
    raw_path, predecessor_path, summary_path = map(Path, sys.argv[1:])
    rows = [json.loads(x) for x in raw_path.read_text().splitlines() if x.strip()]
    predecessor = [json.loads(x) for x in predecessor_path.read_text().splitlines() if x.strip()]
    verdict, instrument_ok, predecessor_ok, gray_motivates, ratios, stops = decision(rows, predecessor)
    aggregate = []
    groups = defaultdict(list)
    for row in rows:
        groups[(row["target"], row["d"], row["arm"])].append(row)
    for (target, d, arm), cell in sorted(groups.items()):
        aggregate.append({
            "target": target, "d": d, "arm": arm, "n": len(cell),
            "median_max_rank": median([r["max_rank"] for r in cell]),
            "median_max_rank_over_capacity": median([r["max_rank"] / r["max_capacity"] for r in cell]),
            "median_parameters": median([r["parameters"] for r in cell]),
            "rank_min": min(r["max_rank"] for r in cell),
            "rank_max": max(r["max_rank"] for r in cell),
        })
    slopes = {}
    for target in ("fresh", "planted"):
        points = []
        for d in (8, 16, 32, 64):
            cell = [r for r in rows if r["arm"] == "natural" and r["target"] == target and r["d"] == d]
            points.append((d, median([r["max_rank"] for r in cell])))
        xs, ys = zip(*[(math.log2(x), math.log2(y)) for x, y in points])
        xb, yb = sum(xs) / len(xs), sum(ys) / len(ys)
        slopes[target] = sum((x - xb) * (y - yb) for x, y in zip(xs, ys)) / sum((x - xb) ** 2 for x in xs)
    summary = {
        "schema": "primefield-ic-kummer-bit-tt-v1",
        "raw_file": raw_path.name,
        "raw_sha256": hashlib.sha256(raw_path.read_bytes()).hexdigest(),
        "predecessor_file": predecessor_path.name,
        "predecessor_sha256": hashlib.sha256(predecessor_path.read_bytes()).hexdigest(),
        "row_count": len(rows),
        "instrument_ok": instrument_ok,
        "predecessor_ok": predecessor_ok,
        "gray_motivates_followup": gray_motivates,
        "decision": verdict,
        "natural_over_shuffled_rank_ratios": ratios,
        "stop_cells": stops,
        "natural_rank_log2_slopes": slopes,
        "aggregate": aggregate,
    }
    summary_path.write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n")
    print(json.dumps({k: summary[k] for k in ("decision", "instrument_ok", "predecessor_ok",
                                               "gray_motivates_followup", "stop_cells",
                                               "natural_rank_log2_slopes")}, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
