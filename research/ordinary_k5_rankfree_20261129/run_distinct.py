#!/usr/bin/env python3
"""Distinct-point five-term decomposition control on a public prime curve."""

import hashlib
import itertools
import json
import resource
import sys
import time
from pathlib import Path

M = 5
SEED = 0x7033315F6D340101
MASK = (1 << 64) - 1


def packed(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":")).encode()


def digest(data):
    return hashlib.sha256(data).hexdigest()


def prime(n):
    return n >= 2 and all(n % d for d in range(2, int(n**0.5) + 1))


class Curve:
    def __init__(self, p, a, b):
        self.p, self.a, self.b = p, a, b
        self.additions = 0
        self.scalar_calls = 0

    def rhs(self, x):
        return (x * x * x + self.a * x + self.b) % self.p

    def add(self, p1, p2):
        self.additions += 1
        if p1 is None:
            return p2
        if p2 is None:
            return p1
        x1, y1 = p1
        x2, y2 = p2
        if x1 == x2 and (y1 + y2) % self.p == 0:
            return None
        if x1 == x2:
            top, bottom = 3 * x1 * x1 + self.a, 2 * y1
        else:
            top, bottom = y2 - y1, x2 - x1
        slope = top * pow(bottom % self.p, -1, self.p) % self.p
        x3 = (slope * slope - x1 - x2) % self.p
        return x3, (slope * (x1 - x3) - y1) % self.p

    def mul(self, k, point):
        self.scalar_calls += 1
        result = None
        while k:
            if k & 1:
                result = self.add(result, point)
            point = self.add(point, point)
            k >>= 1
        return result


def next_word(seed):
    seed = (seed + 0x9E3779B97F4A7C15) & MASK
    z = seed
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & MASK
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & MASK
    return seed, z ^ (z >> 31)


def signed_base(curve, x_bound):
    half = (curve.p - 1) // 2
    base = []
    for x in range(x_bound):
        for y in range(curve.p):
            if y * y % curve.p == curve.rhs(x):
                base.append(((x, int(y > half)), (x, y)))
    base.sort()
    return base


def generic_sum(curve, points):
    partial = None
    for i, point in enumerate(points):
        if i and (partial is None or partial[0] == point[0]):
            return None
        partial = curve.add(partial, point)
    return partial


def insert_row(basis, row, alpha, beta, index, q):
    work = row[:]
    tags = [alpha, beta]
    combination = {index: 1}
    for col in range(len(row)):
        value = work[col]
        if value == 0:
            continue
        if col not in basis:
            inv = pow(value, -1, q)
            basis[col] = (
                [(entry * inv) % q for entry in work],
                [(tag * inv) % q for tag in tags],
                {i: weight * inv % q for i, weight in combination.items()},
            )
            return True, None
        pivot, pivot_tags, pivot_combination = basis[col]
        work = [(entry - value * entry2) % q for entry, entry2 in zip(work, pivot)]
        tags = [(tag - value * tag2) % q for tag, tag2 in zip(tags, pivot_tags)]
        for i, weight in pivot_combination.items():
            new_weight = (combination.get(i, 0) - value * weight) % q
            if new_weight:
                combination[i] = new_weight
            else:
                combination.pop(i, None)
    assert all(entry == 0 for entry in work)
    assert combination
    return False, {"tags": tags, "weights": sorted([i, v] for i, v in combination.items())}


def main():
    if len(sys.argv) != 4:
        raise SystemExit("usage: run_distinct.py fixture.json transcript.jsonl result.json")
    cold_wall, cold_cpu = time.perf_counter(), time.process_time()
    fixture_path, transcript_path, result_path = map(Path, sys.argv[1:])
    fixture_bytes = fixture_path.read_bytes()
    fixture = json.loads(fixture_bytes)
    assert fixture["schema"] == "primefield-ic-e2e/v1"
    p, a, b, q = (fixture[key] for key in ("p", "a", "b", "order"))
    assert prime(p) and prime(q) and p > 3 and 0 <= a < p and 0 <= b < p
    delta_part = (4 * a**3 + 27 * b**2) % p
    discriminant = (-16 * delta_part) % p
    assert discriminant
    j = 1728 * 4 * a**3 * pow(delta_part, -1, p) % p
    assert j not in (0, 1728 % p)
    curve = Curve(p, a, b)
    group_order = 1 + sum(y * y % p == curve.rhs(x) for x in range(p) for y in range(p))
    trace = p + 1 - group_order
    assert group_order == q and trace % p != 0
    g, target = tuple(fixture["generator"]), tuple(fixture["target"])
    for point in (g, target):
        assert point[1] * point[1] % p == curve.rhs(point[0])
        assert curve.mul(q, point) is None
    assert g != target and g is not None

    x_bound = 1
    while x_bound**M < p:
        x_bound += 1
    base = signed_base(curve, x_bound)
    labels = [label for label, _ in base]
    points = [point for _, point in base]
    assert len(set(labels)) == len(labels)
    assert len(points) > 1
    table = {}
    tuple_attempts = 0
    generic_tuples = 0
    for indices in itertools.product(range(len(base)), repeat=M):
        tuple_attempts += 1
        value = generic_sum(curve, [points[i] for i in indices])
        if value is None:
            continue
        generic_tuples += 1
        table.setdefault(value, indices)
    assert tuple_attempts == len(base)**M
    serialized_table = [
        [x, y, [list(labels[i]) for i in table[(x, y)]]]
        for x, y in sorted(table)
    ]
    table_bytes = len(packed(serialized_table))
    build_ms = (time.perf_counter() - cold_wall) * 1000

    transcript = []
    basis = {}
    dependencies = 0
    seen_query_points = set()
    duplicate_points_skipped = 0
    seed = SEED
    recovered = None
    certificate = None
    queries = 0
    stop_reason = "max_queries"
    while queries < min(fixture["max_queries"], 10_000):
        if (time.perf_counter() - cold_wall) * 1000 >= 30_000:
            stop_reason = "wall_cap"
            break
        seed, alpha_word = next_word(seed)
        seed, beta_word = next_word(seed)
        alpha, beta = alpha_word % q, beta_word % q
        value = curve.add(curve.mul(alpha, g), curve.mul(beta, target))
        queries += 1
        if value is None:
            continue
        if value in seen_query_points:
            duplicate_points_skipped += 1
            continue
        seen_query_points.add(value)
        if value not in table:
            continue
        indices = table[value]
        assert generic_sum(curve, [points[i] for i in indices]) == value
        row = [0] * len(base)
        for i in indices:
            row[i] = (row[i] + 1) % q
        independent, dependency = insert_row(basis, row, alpha, beta, len(transcript), q)
        record = {
            "query": queries,
            "alpha": alpha,
            "beta": beta,
            "result": list(value),
            "labels": [list(labels[i]) for i in indices],
            "row": row,
            "independent": independent,
        }
        transcript.append(record)
        if dependency is not None:
            dependencies += 1
            aa, bb = dependency["tags"]
            if bb:
                trial = (-aa * pow(bb, -1, q)) % q
                assert curve.mul(trial, g) == target
                assert len({tuple(transcript[i]["result"]) for i, _ in dependency["weights"]}) >= 2
                recovered = trial
                certificate = dependency
                stop_reason = "recovered"
                break
            assert aa == 0

    transcript_bytes = b"".join(packed(record) + b"\n" for record in transcript)
    transcript_path.write_bytes(transcript_bytes)
    result = {
        "schema": "ordinary-k5-rankfree/distinct-result-v1",
        "fixture_sha256": digest(fixture_bytes),
        "source_sha256": digest(Path(__file__).read_bytes()),
        "protocol_sha256": digest(Path(__file__).with_name("DISTINCT_PROTOCOL.md").read_bytes()),
        "transcript_sha256": digest(transcript_bytes),
        "p": p, "a": a, "b": b, "q": q,
        "group_order": group_order,
        "trace": trace,
        "discriminant": discriminant,
        "j": j,
        "x_bound": x_bound,
        "factor_base": [[*label, *point] for label, point in base],
        "m": M,
        "tuple_attempts": tuple_attempts,
        "generic_tuples": generic_tuples,
        "covered_points": len(table),
        "table_bytes": table_bytes,
        "table_sha256": digest(packed(serialized_table)),
        "build_ms": build_ms,
        "queries": queries,
        "unique_query_points": len(seen_query_points),
        "duplicate_points_skipped": duplicate_points_skipped,
        "successful_rows": len(transcript),
        "independent_rows": len(basis),
        "dependencies": dependencies,
        "dependency_certificate": certificate,
        "recovered_scalar": recovered,
        "stop_reason": stop_reason,
        "group_additions": curve.additions,
        "scalar_calls": curve.scalar_calls,
        "cold_wall_ms": (time.perf_counter() - cold_wall) * 1000,
        "cold_cpu_ms": (time.process_time() - cold_cpu) * 1000,
        "peak_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
    }
    result_path.write_bytes(json.dumps(result, sort_keys=True, indent=2).encode() + b"\n")
    print(json.dumps(result, sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
