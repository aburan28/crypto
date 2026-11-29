#!/usr/bin/env python3
"""Charged five-term MITM control on the public ordinary B677 prime curve."""

import hashlib
import itertools
import json
import math
import resource
import sys
import time
from pathlib import Path

SEED = 0x7033315F6D340101
MASK = (1 << 64) - 1
MAX_QUERIES = 10000
MAX_WALL_S = 120
MAX_RSS_KIB = 512 * 1024


def packed(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":")).encode()


def sha(data):
    return hashlib.sha256(data).hexdigest()


def prime(n):
    return n >= 2 and all(n % d for d in range(2, math.isqrt(n) + 1))


class Curve:
    def __init__(self, p, a, b):
        self.p, self.a, self.b = p, a, b
        self.additions = 0
        self.scalar_calls = 0

    def rhs(self, x):
        return (x * x * x + self.a * x + self.b) % self.p

    def neg(self, point):
        return None if point is None else (point[0], (-point[1]) % self.p)

    def add(self, left, right):
        self.additions += 1
        if left is None:
            return right
        if right is None:
            return left
        x1, y1 = left
        x2, y2 = right
        if x1 == x2 and (y1 + y2) % self.p == 0:
            return None
        if x1 == x2:
            top, bottom = 3 * x1 * x1 + self.a, 2 * y1
        else:
            top, bottom = y2 - y1, x2 - x1
        slope = top * pow(bottom % self.p, -1, self.p) % self.p
        x3 = (slope * slope - x1 - x2) % self.p
        return (x3, (slope * (x1 - x3) - y1) % self.p)

    def mul(self, scalar, point):
        self.scalar_calls += 1
        out = None
        while scalar:
            if scalar & 1:
                out = self.add(out, point)
            point = self.add(point, point)
            scalar >>= 1
        return out


def splitmix(state):
    state = (state + 0x9E3779B97F4A7C15) & MASK
    z = state
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & MASK
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & MASK
    return state, z ^ (z >> 31)


def generic_sum(curve, points):
    partial = None
    for position, point in enumerate(points):
        if position and (partial is None or partial[0] == point[0]):
            return None
        partial = curve.add(partial, point)
    return partial


def signed_base(curve, x_bound):
    assert curve.p % 4 == 3
    base = []
    for x in range(x_bound):
        value = curve.rhs(x)
        if value == 0:
            base.append((x, 0, 0))
        elif pow(value, (curve.p - 1) // 2, curve.p) == 1:
            root = pow(value, (curve.p + 1) // 4, curve.p)
            for y in (root, curve.p - root):
                base.append((x, int(y > (curve.p - 1) // 2), y))
    return sorted(base)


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
        pivot, pivot_tags, pivot_combo = basis[col]
        work = [(entry - value * other) % q for entry, other in zip(work, pivot)]
        tags = [(tag - value * other) % q for tag, other in zip(tags, pivot_tags)]
        for i, weight in pivot_combo.items():
            updated = (combination.get(i, 0) - value * weight) % q
            if updated:
                combination[i] = updated
            else:
                combination.pop(i, None)
    assert all(value == 0 for value in work) and combination
    return False, {"tags": tags, "weights": sorted([i, w] for i, w in combination.items())}


def main():
    if len(sys.argv) != 4:
        raise SystemExit("usage: run_successor.py fixture.json transcript.jsonl result.json")
    start_wall, start_cpu = time.perf_counter(), time.process_time()
    fixture_path, transcript_path, result_path = map(Path, sys.argv[1:])
    fixture_bytes = fixture_path.read_bytes()
    fixture = json.loads(fixture_bytes)
    assert fixture["schema"] == "primefield-ic-e2e/v1"
    p, a, b, q = (fixture[key] for key in ("p", "a", "b", "order"))
    assert (p, a, b, q) == (2147483647, 847514846, 2087444724, 2147446831)
    assert prime(p) and prime(q) and p % 4 == 3
    assert 0 <= a < p and 0 <= b < p
    delta = (4 * a**3 + 27 * b**2) % p
    discriminant = (-16 * delta) % p
    assert discriminant
    j = 1728 * 4 * a**3 * pow(delta, -1, p) % p
    assert j not in (0, 1728 % p)
    trace = p + 1 - q
    assert trace * trace <= 4 * p and trace % p != 0 and q > 4 * math.isqrt(p) + 4
    assert all(pow(p, k, q) != 1 for k in range(1, 129))
    curve = Curve(p, a, b)
    g, target = tuple(fixture["generator"]), tuple(fixture["target"])
    for point in (g, target):
        assert 0 <= point[0] < p and 0 <= point[1] < p
        assert point[1] ** 2 % p == curve.rhs(point[0])
        assert curve.mul(q, point) is None
    assert g != target

    x_bound = 1
    while x_bound**5 < p:
        x_bound += 1
    base = signed_base(curve, x_bound)
    points = [(x, y) for x, _, y in base]
    x_columns = sorted({x for x, _, _ in base})
    column_of = {x: i for i, x in enumerate(x_columns)}
    assert len(base) == 70 and len(x_columns) == 35 and g not in points

    triples = {}
    triple_hash = hashlib.sha256()
    triple_bytes = 0
    triple_attempts = 0
    stored_triples = 0
    for indices in itertools.product(range(len(base)), repeat=3):
        triple_attempts += 1
        value = generic_sum(curve, [points[i] for i in indices])
        if value is None:
            continue
        triples.setdefault(value, []).append(indices)
        line = packed([*indices, list(value)]) + b"\n"
        triple_hash.update(line)
        triple_bytes += len(line)
        stored_triples += 1
    assert triple_attempts == len(base) ** 3
    pairs = []
    for i, k in itertools.product(range(len(base)), repeat=2):
        pair_sum = curve.add(points[i], points[k])
        pairs.append((i, k, curve.neg(pair_sum)))
    assert len(pairs) == len(base) ** 2
    build_ms = (time.perf_counter() - start_wall) * 1000
    build_cpu_ms = (time.process_time() - start_cpu) * 1000
    build_additions = curve.additions

    seed = SEED
    queries = 0
    pair_probes = 0
    candidate_checks = 0
    duplicate_points_skipped = 0
    seen_query_points = set()
    transcript = []
    basis = {}
    dependencies = 0
    certificate = None
    recovered = None
    stop_reason = "max_queries"
    while queries < min(MAX_QUERIES, fixture["max_queries"]):
        if time.perf_counter() - start_wall >= MAX_WALL_S:
            stop_reason = "wall_cap"
            break
        if resource.getrusage(resource.RUSAGE_SELF).ru_maxrss >= MAX_RSS_KIB:
            stop_reason = "rss_cap"
            break
        seed, alpha_word = splitmix(seed)
        seed, beta_word = splitmix(seed)
        alpha, beta = alpha_word % q, beta_word % q
        point = curve.add(curve.mul(alpha, g), curve.mul(beta, target))
        queries += 1
        if point is None:
            continue
        if point in seen_query_points:
            duplicate_points_skipped += 1
            continue
        seen_query_points.add(point)
        best = None
        for i, k, neg_pair in pairs:
            pair_probes += 1
            complement = curve.add(point, neg_pair)
            for triple in triples.get(complement, ()):
                candidate_checks += 1
                indices = triple + (i, k)
                if best is not None and indices >= best:
                    continue
                if generic_sum(curve, [points[t] for t in indices]) == point:
                    best = indices
        if best is None:
            continue
        assert generic_sum(curve, [points[t] for t in best]) == point
        row = [0] * len(x_columns)
        for i in best:
            x, sign, _ = base[i]
            row[column_of[x]] = (row[column_of[x]] + (1 if sign == 0 else -1)) % q
        independent, dependency = insert_row(basis, row, alpha, beta, len(transcript), q)
        transcript.append({
            "query": queries, "alpha": alpha, "beta": beta,
            "result": list(point), "indices": list(best),
            "labels": [[base[i][0], base[i][1]] for i in best],
            "row": row, "independent": independent,
        })
        if dependency is not None:
            dependencies += 1
            aa, bb = dependency["tags"]
            if bb:
                trial = (-aa * pow(bb, -1, q)) % q
                assert curve.mul(trial, g) == target
                assert len({tuple(transcript[i]["result"]) for i, _ in dependency["weights"]}) >= 2
                certificate = dependency
                recovered = trial
                stop_reason = "recovered"
                break
            assert aa == 0

    transcript_bytes = b"".join(packed(record) + b"\n" for record in transcript)
    transcript_path.write_bytes(transcript_bytes)
    result = {
        "schema": "ordinary-k5-b677-mitm/successor-result-v1",
        "fixture_sha256": sha(fixture_bytes),
        "source_sha256": sha(Path(__file__).read_bytes()),
        "protocol_sha256": sha(Path(__file__).with_name("SUCCESSOR_PROTOCOL.md").read_bytes()),
        "transcript_sha256": sha(transcript_bytes),
        "p": p, "a": a, "b": b, "q": q,
        "trace": trace, "discriminant": discriminant, "j": j,
        "embedding_degree_lower_bound": 128,
        "x_bound": x_bound, "factor_base": [list(item) for item in base],
        "x_columns": x_columns, "generator_in_base": g in points,
        "triple_attempts": triple_attempts,
        "stored_triples": stored_triples,
        "distinct_triple_sums": len(triples),
        "triple_stream_bytes": triple_bytes,
        "triple_stream_sha256": triple_hash.hexdigest(),
        "pair_count": len(pairs),
        "build_ms": build_ms, "build_cpu_ms": build_cpu_ms,
        "build_additions": build_additions,
        "queries": queries, "unique_query_points": len(seen_query_points),
        "duplicate_points_skipped": duplicate_points_skipped,
        "pair_probes": pair_probes, "candidate_checks": candidate_checks,
        "successful_rows": len(transcript), "independent_rank": len(basis),
        "dependencies": dependencies,
        "dependency_certificate": certificate,
        "recovered_scalar": recovered, "stop_reason": stop_reason,
        "group_additions": curve.additions, "scalar_calls": curve.scalar_calls,
        "cold_wall_ms": (time.perf_counter() - start_wall) * 1000,
        "cold_cpu_ms": (time.process_time() - start_cpu) * 1000,
        "peak_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
    }
    result_path.write_bytes(json.dumps(result, sort_keys=True, indent=2).encode() + b"\n")
    print(json.dumps(result, sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
