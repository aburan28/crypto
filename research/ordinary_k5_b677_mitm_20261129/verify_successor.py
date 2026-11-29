#!/usr/bin/env python3
"""Independent public-coordinate replay of the ordinary B677 five-sum control."""

import hashlib
import itertools
import json
import math
import sys
from pathlib import Path

MASK64 = (1 << 64) - 1


def digest(data):
    return hashlib.sha256(data).hexdigest()


def canonical(obj):
    return json.dumps(obj, separators=(",", ":"), sort_keys=True).encode()


def is_prime(n):
    if n < 2:
        return False
    for d in range(2, math.isqrt(n) + 1):
        if n % d == 0:
            return False
    return True


def plus(left, right, p, a):
    if left is None:
        return right
    if right is None:
        return left
    x1, y1 = left
    x2, y2 = right
    if x1 == x2 and (y1 + y2) % p == 0:
        return None
    if x1 == x2:
        slope = (3 * x1 * x1 + a) * pow(2 * y1 % p, -1, p) % p
    else:
        slope = (y2 - y1) * pow((x2 - x1) % p, -1, p) % p
    x3 = (slope * slope - x1 - x2) % p
    return x3, (slope * (x1 - x3) - y1) % p


def scale(k, point, p, a):
    out = None
    while k:
        if k & 1:
            out = plus(out, point, p, a)
        point = plus(point, point, p, a)
        k //= 2
    return out


def negate(point, p):
    return None if point is None else (point[0], -point[1] % p)


def generic(points, p, a):
    total = None
    for position, point in enumerate(points):
        if position > 0 and (total is None or total[0] == point[0]):
            return None
        total = plus(total, point, p, a)
    return total


def next64(state):
    state = (state + 0x9E3779B97F4A7C15) & MASK64
    value = state
    value ^= value >> 30
    value = value * 0xBF58476D1CE4E5B9 & MASK64
    value ^= value >> 27
    value = value * 0x94D049BB133111EB & MASK64
    return state, value ^ (value >> 31)


def rank_flags(rows, q):
    pivots = {}
    flags = []
    for source in rows:
        work = source[:]
        independent = False
        for c in range(len(work)):
            value = work[c]
            if value == 0:
                continue
            if c not in pivots:
                pivots[c] = [v * pow(value, -1, q) % q for v in work]
                independent = True
                break
            work = [(v - value * w) % q for v, w in zip(work, pivots[c])]
        flags.append(independent)
    return flags, len(pivots)


def main():
    if len(sys.argv) != 5:
        raise SystemExit("usage: verify_successor.py fixture.json transcript.jsonl result.json verdict.json")
    fixture_path, transcript_path, result_path, verdict_path = map(Path, sys.argv[1:])
    fixture_bytes = fixture_path.read_bytes()
    transcript_bytes = transcript_path.read_bytes()
    result_bytes = result_path.read_bytes()
    fixture = json.loads(fixture_bytes)
    result = json.loads(result_bytes)
    records = [json.loads(line) for line in transcript_bytes.splitlines()]
    assert result["schema"] == "ordinary-k5-b677-mitm/successor-result-v1"
    assert result["fixture_sha256"] == digest(fixture_bytes)
    assert result["source_sha256"] == digest(Path(__file__).with_name("run_successor.py").read_bytes())
    assert result["protocol_sha256"] == digest(Path(__file__).with_name("SUCCESSOR_PROTOCOL.md").read_bytes())
    assert result["transcript_sha256"] == digest(transcript_bytes)
    p, a, b, q = (fixture[key] for key in ("p", "a", "b", "order"))
    assert (p, a, b, q) == tuple(result[key] for key in ("p", "a", "b", "q"))
    assert is_prime(p) and is_prime(q) and p % 4 == 3
    delta = (4 * a**3 + 27 * b**2) % p
    assert result["discriminant"] == -16 * delta % p != 0
    assert result["j"] == 1728 * 4 * a**3 * pow(delta, -1, p) % p
    assert result["j"] not in (0, 1728 % p)
    trace = p + 1 - q
    assert result["trace"] == trace and trace * trace <= 4 * p and trace % p != 0
    assert q > 4 * math.isqrt(p) + 4
    assert result["embedding_degree_lower_bound"] == 128
    assert all(pow(p, k, q) != 1 for k in range(1, 129))
    g, target = tuple(fixture["generator"]), tuple(fixture["target"])
    for point in (g, target):
        assert 0 <= point[0] < p and 0 <= point[1] < p
        assert point[1] ** 2 % p == (point[0] ** 3 + a * point[0] + b) % p
        assert scale(q, point, p, a) is None

    x_bound = next(x for x in range(1, p) if x**5 >= p)
    assert result["x_bound"] == x_bound
    entries = []
    for x in range(x_bound):
        value = (x**3 + a * x + b) % p
        if value == 0:
            entries.append((x, 0, 0))
        elif pow(value, (p - 1) // 2, p) == 1:
            y = pow(value, (p + 1) // 4, p)
            assert y * y % p == value
            entries.append((x, int(y > (p - 1) // 2), y))
            y2 = -y % p
            entries.append((x, int(y2 > (p - 1) // 2), y2))
    entries.sort()
    assert result["factor_base"] == [list(entry) for entry in entries]
    points = [(x, y) for x, _, y in entries]
    columns = sorted({x for x, _, _ in entries})
    assert result["x_columns"] == columns
    assert result["generator_in_base"] == (g in points)
    col_of = {x: c for c, x in enumerate(columns)}

    table = {}
    table_digest = hashlib.sha256()
    total_bytes = 0
    stored = 0
    for triple in itertools.product(range(len(entries)), repeat=3):
        value = generic([points[i] for i in triple], p, a)
        if value is None:
            continue
        table.setdefault(value, []).append(triple)
        line = canonical([*triple, list(value)]) + b"\n"
        table_digest.update(line)
        total_bytes += len(line)
        stored += 1
    assert result["triple_attempts"] == len(entries) ** 3
    assert result["stored_triples"] == stored
    assert result["distinct_triple_sums"] == len(table)
    assert result["triple_stream_bytes"] == total_bytes
    assert result["triple_stream_sha256"] == table_digest.hexdigest()
    pair_values = [(i, j, negate(plus(points[i], points[j], p, a), p))
                   for i, j in itertools.product(range(len(entries)), repeat=2)]
    assert result["pair_count"] == len(pair_values) == len(entries) ** 2

    state = 0x7033315F6D340101
    seen = set()
    duplicate_count = 0
    probes = 0
    candidates = 0
    record_pos = 0
    for query in range(1, result["queries"] + 1):
        state, aword = next64(state)
        state, bword = next64(state)
        alpha, beta = aword % q, bword % q
        value = plus(scale(alpha, g, p, a), scale(beta, target, p, a), p, a)
        if value is None:
            continue
        if value in seen:
            duplicate_count += 1
            continue
        seen.add(value)
        best = None
        for i, j, neg_pair in pair_values:
            probes += 1
            complement = plus(value, neg_pair, p, a)
            for triple in table.get(complement, ()):
                candidates += 1
                indices = triple + (i, j)
                if best is None or indices < best:
                    if generic([points[k] for k in indices], p, a) == value:
                        best = indices
        if best is None:
            continue
        assert record_pos < len(records), f"missing query {query}"
        record = records[record_pos]
        assert (record["query"], record["alpha"], record["beta"]) == (query, alpha, beta)
        assert record["result"] == list(value)
        assert record["indices"] == list(best)
        assert record["labels"] == [[entries[k][0], entries[k][1]] for k in best]
        row = [0] * len(columns)
        for k in best:
            x, sign, _ = entries[k]
            row[col_of[x]] += 1 if sign == 0 else -1
        assert record["row"] == [v % q for v in row]
        # Independently replay the public group identity represented by the row.
        total = None
        for c, coeff in enumerate(row):
            if coeff:
                canonical_point = next((x, y) for x, sign, y in entries if x == columns[c] and sign == 0)
                total = plus(total, scale(abs(coeff), canonical_point if coeff > 0 else negate(canonical_point, p), p, a), p, a)
        assert total == value
        record_pos += 1
    assert record_pos == len(records) == result["successful_rows"]
    assert len(seen) == result["unique_query_points"]
    assert duplicate_count == result["duplicate_points_skipped"]
    assert probes == result["pair_probes"]
    assert candidates == result["candidate_checks"]
    assert len({tuple(record["result"]) for record in records}) == len(records)
    flags, rank = rank_flags([record["row"] for record in records], q)
    assert flags == [record["independent"] for record in records]
    assert rank == result["independent_rank"]
    assert result["dependencies"] == len(records) - rank
    certificate = result["dependency_certificate"]
    if result["stop_reason"] == "recovered":
        assert certificate is not None and records and records[-1]["query"] == result["queries"]
        assert records[-1]["independent"] is False
        weights = certificate["weights"]
        assert weights and len({i for i, _ in weights}) == len(weights)
        assert all(0 <= i < len(records) and 0 < weight < q for i, weight in weights)
        assert len({tuple(records[i]["result"]) for i, _ in weights}) >= 2
        assert all(sum(weight * records[i]["row"][c] for i, weight in weights) % q == 0
                   for c in range(len(columns)))
        aa = sum(weight * records[i]["alpha"] for i, weight in weights) % q
        bb = sum(weight * records[i]["beta"] for i, weight in weights) % q
        assert certificate["tags"] == [aa, bb] and bb != 0
        scalar = -aa * pow(bb, -1, q) % q
        assert scalar == result["recovered_scalar"] and scale(scalar, g, p, a) == target
    else:
        assert result["stop_reason"] in ("max_queries", "wall_cap", "rss_cap")
        assert certificate is None and result["recovered_scalar"] is None
    assert 0 <= result["queries"] <= min(10000, fixture["max_queries"])
    if result["stop_reason"] == "max_queries":
        assert result["queries"] == min(10000, fixture["max_queries"])
    assert result["cold_wall_ms"] >= result["build_ms"] >= 0
    assert result["cold_cpu_ms"] >= result["build_cpu_ms"] >= 0
    assert result["group_additions"] >= result["build_additions"] > 0
    assert result["scalar_calls"] >= 2 * result["queries"] + 2
    verdict = {
        "schema": "ordinary-k5-b677-mitm/successor-verification-v1",
        "verdict": "PASS",
        "fixture_sha256": digest(fixture_bytes),
        "source_sha256": digest(Path(__file__).with_name("run_successor.py").read_bytes()),
        "verifier_sha256": digest(Path(__file__).read_bytes()),
        "transcript_sha256": digest(transcript_bytes),
        "result_sha256": digest(result_bytes),
        "rows_replayed": len(records), "independent_rank": rank,
        "triple_stream_sha256": table_digest.hexdigest(),
        "pair_probes_replayed": probes,
        "recovered_scalar": result["recovered_scalar"],
    }
    verdict_path.write_bytes(json.dumps(verdict, sort_keys=True, indent=2).encode() + b"\n")
    print(json.dumps(verdict, sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
