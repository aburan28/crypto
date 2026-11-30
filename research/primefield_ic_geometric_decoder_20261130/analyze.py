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


def slope(points):
    if any(y <= 0 for _, y in points):
        return None
    xs = [math.log2(x) for x, _ in points]
    ys = [math.log2(y) for _, y in points]
    xbar = sum(xs) / len(xs)
    ybar = sum(ys) / len(ys)
    den = sum((x - xbar) ** 2 for x in xs)
    return sum((x - xbar) * (y - ybar) for x, y in zip(xs, ys)) / den


def decide(rows):
    matrices = [r for r in rows if r["type"] == "matrix"]
    geometry = [r for r in matrices if r["control"] == "geometry"]
    hankel = [r for r in matrices if r["control"] == "hankel"]
    instrument_ok = (
        len([r for r in rows if r["type"] == "meta"]) == 12
        and len(matrices) == 288
        and len(geometry) == 96
        and all(r["roundtrip"] and r["rank_repeat"] for r in matrices)
        and all(r["disp_h"] == 0 and r["fourier_support"] <= r["d"] for r in hankel)
        and all(
            r["mismatches"] == 0
            and r["replay_failures"] == 0
            and r["zeros"] == r["baseline_hits"] == r["witness_count"]
            for r in geometry
        )
    )
    selected = [r for r in geometry if r["d"] in (32, 64)]
    advance = instrument_ok and all(
        min(r["disp_h"], r["disp_t"]) <= 8 and r["fourier_support"] <= 8 * r["d"]
        for r in selected
    )
    control_ratios = {}
    for metric in ("min_disp", "fourier_support"):
        geo_values = [min(r["disp_h"], r["disp_t"]) if metric == "min_disp" else r[metric]
                      for r in selected]
        shuffled = [r for r in matrices if r["control"] == "shuffled" and r["d"] in (32, 64)]
        shuf_values = [min(r["disp_h"], r["disp_t"]) if metric == "min_disp" else r[metric]
                       for r in shuffled]
        ratio = median(shuf_values) / median(geo_values) if median(geo_values) else 1.0
        control_ratios[metric] = ratio
        advance = advance and ratio >= 0.9
    stop_cells = {}
    dense_stop = instrument_ok
    for target in ("fresh", "planted"):
        for d in (32, 64):
            cell = [r for r in geometry if r["target"] == target and r["d"] == d]
            disp = median([min(r["disp_h"], r["disp_t"]) / d for r in cell])
            support = median([r["fourier_support"] / (d * d) for r in cell])
            stop_cells[f"{target}-d{d}"] = {
                "median_min_disp_over_d": disp,
                "median_fourier_over_d2": support,
            }
            dense_stop = dense_stop and disp >= 0.5 and support >= 0.5
    if not instrument_ok:
        decision = "INSTRUMENT_FAILURE"
    elif advance:
        decision = "STRUCTURE_ADVANCE"
    elif dense_stop:
        decision = "DENSE_STRUCTURE_STOP"
    else:
        decision = "INCONCLUSIVE_STRUCTURE"
    return decision, instrument_ok, control_ratios, stop_cells


def main():
    if len(sys.argv) != 3:
        raise SystemExit("usage: analyze.py RAW.jsonl SUMMARY.json")
    raw_path = Path(sys.argv[1])
    rows = [json.loads(line) for line in raw_path.read_text().splitlines() if line.strip()]
    decision, instrument_ok, control_ratios, stop_cells = decide(rows)
    geometry = [r for r in rows if r["type"] == "matrix" and r["control"] == "geometry"]
    matrices = [r for r in rows if r["type"] == "matrix"]
    aggregate = []
    groups = defaultdict(list)
    for r in matrices:
        groups[(r["target"], r["d"], r["control"])].append(r)
    for (target, d, control), cell in sorted(groups.items()):
        aggregate.append({
            "target": target,
            "d": d,
            "control": control,
            "n": len(cell),
            "median_rank": median([r["rank"] for r in cell]),
            "median_min_disp": median([min(r["disp_h"], r["disp_t"]) for r in cell]),
            "median_min_disp_over_d": median([min(r["disp_h"], r["disp_t"]) / d for r in cell]),
            "median_fourier_support": median([r["fourier_support"] for r in cell]),
            "median_fourier_over_d2": median([r["fourier_support"] / (d * d) for r in cell]),
        })
    slopes = {}
    for target in ("fresh", "planted"):
        disp_points = []
        support_points = []
        for d in (8, 16, 32, 64):
            cell = [r for r in geometry if r["target"] == target and r["d"] == d]
            disp_points.append((d, median([min(r["disp_h"], r["disp_t"]) for r in cell])))
            support_points.append((d, median([r["fourier_support"] for r in cell])))
        slopes[target] = {
            "min_displacement_log2_slope": slope(disp_points),
            "fourier_support_log2_slope": slope(support_points),
            "points": {"displacement": disp_points, "fourier": support_points},
        }
    summary = {
        "schema": "primefield-ic-cyclic-zero-test-v1",
        "raw_file": raw_path.name,
        "raw_sha256": hashlib.sha256(raw_path.read_bytes()).hexdigest(),
        "row_count": len(rows),
        "meta_count": sum(r["type"] == "meta" for r in rows),
        "matrix_count": len(matrices),
        "geometry_count": len(geometry),
        "semantic_mismatches": sum(r.get("mismatches", 0) for r in geometry),
        "replay_failures": sum(r.get("replay_failures", 0) for r in geometry),
        "witnesses": sum(r.get("witness_count", 0) for r in geometry),
        "instrument_ok": instrument_ok,
        "decision": decision,
        "control_ratios": control_ratios,
        "stop_cells": stop_cells,
        "slopes": slopes,
        "aggregate": aggregate,
    }
    Path(sys.argv[2]).write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n")
    print(json.dumps({
        "decision": decision,
        "instrument_ok": instrument_ok,
        "semantic_mismatches": summary["semantic_mismatches"],
        "replay_failures": summary["replay_failures"],
        "witnesses": summary["witnesses"],
        "stop_cells": stop_cells,
        "slopes": slopes,
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
