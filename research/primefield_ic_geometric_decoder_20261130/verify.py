#!/usr/bin/env python3
import hashlib
import json
import statistics
import sys
from pathlib import Path


INF = None


def inv(x, p):
    return pow(x, p - 2, p)


def neg(point, p):
    if point is None:
        return None
    x, y = point
    return (x, 0 if y == 0 else p - y)


def add(left, right, p, a):
    if left is None:
        return right
    if right is None:
        return left
    x1, y1 = left
    x2, y2 = right
    if x1 == x2 and (y1 + y2) % p == 0:
        return None
    if left == right:
        lam = ((3 * x1 * x1 + a) * inv(2 * y1 % p, p)) % p
    else:
        lam = ((y2 - y1) * inv((x2 - x1) % p, p)) % p
    x3 = (lam * lam - x1 - x2) % p
    return (x3, (lam * (x1 - x3) - y1) % p)


def point_sum(points, p, a):
    out = None
    for point in points:
        out = add(out, point, p, a)
    return out


def on_curve(point, p, a, b):
    if point is None:
        return True
    x, y = point
    return (y * y - (x * x * x + a * x + b)) % p == 0


def parse_point(value):
    return None if value is None else tuple(value)


def median(values):
    return statistics.median(values)


def recompute_decision(rows):
    matrices = [r for r in rows if r["type"] == "matrix"]
    geometry = [r for r in matrices if r["control"] == "geometry"]
    hankel = [r for r in matrices if r["control"] == "hankel"]
    ok = (
        len([r for r in rows if r["type"] == "meta"]) == 12
        and len(matrices) == 288 and len(geometry) == 96
        and all(r["roundtrip"] and r["rank_repeat"] for r in matrices)
        and all(r["disp_h"] == 0 and r["fourier_support"] <= r["d"] for r in hankel)
        and all(r["mismatches"] == r["replay_failures"] == 0
                and r["zeros"] == r["baseline_hits"] == r["witness_count"] for r in geometry)
    )
    selected = [r for r in geometry if r["d"] in (32, 64)]
    advance = ok and all(min(r["disp_h"], r["disp_t"]) <= 8
                         and r["fourier_support"] <= 8 * r["d"] for r in selected)
    for metric in ("disp", "support"):
        gv = [min(r["disp_h"], r["disp_t"]) if metric == "disp" else r["fourier_support"]
              for r in selected]
        sv = [min(r["disp_h"], r["disp_t"]) if metric == "disp" else r["fourier_support"]
              for r in matrices if r["control"] == "shuffled" and r["d"] in (32, 64)]
        advance = advance and (median(sv) / median(gv) if median(gv) else 1) >= 0.9
    dense = ok
    for target in ("fresh", "planted"):
        for d in (32, 64):
            cell = [r for r in geometry if r["target"] == target and r["d"] == d]
            dense = dense and median([min(r["disp_h"], r["disp_t"]) / d for r in cell]) >= 0.5
            dense = dense and median([r["fourier_support"] / (d * d) for r in cell]) >= 0.5
    if not ok:
        return "INSTRUMENT_FAILURE"
    if advance:
        return "STRUCTURE_ADVANCE"
    if dense:
        return "DENSE_STRUCTURE_STOP"
    return "INCONCLUSIVE_STRUCTURE"


def main():
    if len(sys.argv) != 3:
        raise SystemExit("usage: verify.py RAW.jsonl SUMMARY.json")
    raw_path = Path(sys.argv[1])
    summary_path = Path(sys.argv[2])
    rows = [json.loads(line) for line in raw_path.read_text().splitlines() if line.strip()]
    summary = json.loads(summary_path.read_text())
    errors = []
    meta = {(r["field"], r["d"]): r for r in rows if r["type"] == "meta"}
    factor_bases = {}
    for key, row in meta.items():
        p, a, b, d = row["p"], row["a"], row["b"], row["d"]
        if (4 * a * a * a + 27 * b * b) % p != row["discriminant"] or row["discriminant"] == 0:
            errors.append(f"bad discriminant {key}")
        if pow(row["zeta"], d, p) != 1 or (d > 1 and pow(row["zeta"], d // 2, p) == 1):
            errors.append(f"bad root order {key}")
        roots = [parse_point(x) for x in row["roots"]]
        if len(roots) != d:
            errors.append(f"bad root length {key}")
        x = row["g"]
        signed = []
        for point in roots:
            if point is not None:
                if point[0] != x or not on_curve(point, p, a, b) or point[1] > (p - point[1]) % p:
                    errors.append(f"bad canonical root {key}")
                signed.append(point)
                other = neg(point, p)
                if other != point:
                    signed.append(other)
            x = x * row["zeta"] % p
        if sum(x is not None for x in roots) != row["lift_count"] or len(signed) != row["factor_base_size"]:
            errors.append(f"bad factor-base count {key}")
        pair_points = set()
        pair_x = set()
        for left in signed:
            for right in signed:
                total = add(left, right, p, a)
                pair_points.add(total)
                if total is not None:
                    pair_x.add(total[0])
        if len(pair_points) != row["pair_point_size"] or len(pair_x) != row["pair_x_size"]:
            errors.append(f"bad pair support count {key}")
        if (None in pair_points) != row["pair_inf"]:
            errors.append(f"bad infinity bit {key}")
        source = [parse_point(x) for x in row["planted_source"]]
        if any(point not in signed for point in source):
            errors.append(f"bad planted source {key}")
        factor_bases[key] = set(signed)
    witness_count = 0
    for row in rows:
        if row.get("control") != "geometry":
            continue
        p, a, b = row["p"], row["a"], row["b"]
        target = (row["target_x"], row["target_y"])
        if not on_curve(target, p, a, b):
            errors.append("target off curve")
        witnesses = [[parse_point(x) for x in witness] for witness in row["witnesses"]]
        if len(witnesses) != row["witness_count"]:
            errors.append("witness count mismatch")
        for witness in witnesses:
            witness_count += 1
            if any(point not in factor_bases[(row["field"], row["d"])] for point in witness):
                errors.append("witness outside factor base")
            if any(not on_curve(point, p, a, b) for point in witness):
                errors.append("witness off curve")
            if point_sum(witness, p, a) != target:
                errors.append("witness sum mismatch")
    raw_hash = hashlib.sha256(raw_path.read_bytes()).hexdigest()
    if raw_hash != summary["raw_sha256"]:
        errors.append("raw hash mismatch")
    decision = recompute_decision(rows)
    if decision != summary["decision"]:
        errors.append("decision mismatch")
    result = {
        "status": "PASS" if not errors else "FAIL",
        "errors": errors,
        "raw_sha256": raw_hash,
        "summary_sha256": hashlib.sha256(summary_path.read_bytes()).hexdigest(),
        "meta_checked": len(meta),
        "witnesses_checked": witness_count,
        "decision": decision,
    }
    print(json.dumps(result, indent=2, sort_keys=True))
    raise SystemExit(0 if not errors else 1)


if __name__ == "__main__":
    main()
