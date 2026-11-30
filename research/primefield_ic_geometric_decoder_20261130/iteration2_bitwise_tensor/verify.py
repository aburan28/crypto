#!/usr/bin/env python3
import hashlib
import json
import math
import statistics
import sys
from pathlib import Path


def key(row):
    return row["field"], row["d"], row["target"], row["sign1"], row["sign2"]


def med(values):
    return statistics.median(values)


def main():
    if len(sys.argv) != 4:
        raise SystemExit("usage: verify.py RAW2.jsonl RAW1.jsonl SUMMARY.json")
    raw2, raw1, summary_file = map(Path, sys.argv[1:])
    rows = [json.loads(x) for x in raw2.read_text().splitlines() if x.strip()]
    prior_rows = [json.loads(x) for x in raw1.read_text().splitlines() if x.strip()]
    summary = json.loads(summary_file.read_text())
    errors = []
    if len(rows) != 384:
        errors.append("row count")
    prior = {key(r): r for r in prior_rows if r.get("control") == "geometry"}
    natural = [r for r in rows if r["arm"] == "natural"]
    for row in rows:
        t = int(math.log2(row["d"]))
        expected_caps = [min(4 ** k, 4 ** (t - k)) for k in range(1, t)]
        if row["capacities"] != expected_caps or len(row["ranks"]) != t - 1:
            errors.append("profile dimensions")
        ranks = [1] + row["ranks"] + [1]
        parameters = sum(4 * ranks[k] * ranks[k + 1] for k in range(t))
        if parameters != row["parameters"] or max(row["ranks"]) != row["max_rank"]:
            errors.append("profile arithmetic")
        if max(expected_caps) != row["max_capacity"] or not row["rank_repeat"]:
            errors.append("capacity or repeat")
        if row["arm"] == "rank1" and any(r != 1 for r in row["ranks"]):
            errors.append("rank1 control")
    compare = [("rank", "pre_rank"), ("disp_h", "pre_disp_h"), ("disp_t", "pre_disp_t"),
               ("fourier_support", "pre_fourier_support"), ("roundtrip", "pre_roundtrip"),
               ("rank_repeat", "pre_rank_repeat"), ("zeros", "zeros"),
               ("baseline_hits", "baseline_hits"), ("mismatches", "mismatches"),
               ("replay_failures", "replay_failures"), ("witness_count", "witness_count")]
    for row in natural:
        old = prior.get(key(row))
        if old is None or any(old[a] != row[b] for a, b in compare):
            errors.append("predecessor mismatch")
    instrument_ok = not errors and len(natural) == len(prior) == 96
    selected = [r for r in natural if r["d"] in (32, 64)]
    advance = instrument_ok and all(r["max_rank"] <= 8
                                    and r["parameters"] <= 256 * int(math.log2(r["d"])) for r in selected)
    for target in ("fresh", "planted"):
        for d in (32, 64):
            gv = [r["max_rank"] for r in natural if r["target"] == target and r["d"] == d]
            sv = [r["max_rank"] for r in rows if r["arm"] == "shuffled"
                  and r["target"] == target and r["d"] == d]
            advance = advance and med(gv) <= 0.9 * med(sv)
    dense = instrument_ok
    for target in ("fresh", "planted"):
        for d in (32, 64):
            cell = [r for r in natural if r["target"] == target and r["d"] == d]
            dense = dense and med([r["max_rank"] / r["max_capacity"] for r in cell]) >= 0.75
    verdict = ("TENSOR_INSTRUMENT_FAILURE" if not instrument_ok else
               "TENSOR_ADVANCE" if advance else "TENSOR_DENSE_STOP" if dense else "TENSOR_INCONCLUSIVE")
    if hashlib.sha256(raw2.read_bytes()).hexdigest() != summary["raw_sha256"]:
        errors.append("raw hash")
    if hashlib.sha256(raw1.read_bytes()).hexdigest() != summary["predecessor_sha256"]:
        errors.append("predecessor hash")
    if verdict != summary["decision"]:
        errors.append("decision")
    print(json.dumps({
        "status": "PASS" if not errors else "FAIL",
        "errors": errors,
        "rows_checked": len(rows),
        "predecessor_cells_checked": len(natural),
        "decision": verdict,
        "raw_sha256": hashlib.sha256(raw2.read_bytes()).hexdigest(),
        "summary_sha256": hashlib.sha256(summary_file.read_bytes()).hexdigest(),
    }, indent=2, sort_keys=True))
    raise SystemExit(0 if not errors else 1)


if __name__ == "__main__":
    main()
