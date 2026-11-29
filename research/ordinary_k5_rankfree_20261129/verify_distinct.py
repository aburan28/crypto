#!/usr/bin/env python3
"""Independent cyclic-table replay of the distinct-point five-term control."""

import hashlib
import itertools
import json
import sys
from pathlib import Path

MASK64 = (1 << 64) - 1


def sha(data):
    return hashlib.sha256(data).hexdigest()


def canonical(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":")).encode()


def is_prime(n):
    if n < 2:
        return False
    divisor = 2
    while divisor * divisor <= n:
        if n % divisor == 0:
            return False
        divisor += 1
    return True


def add(p1, p2, prime, a):
    if p1 is None:
        return p2
    if p2 is None:
        return p1
    x1, y1 = p1
    x2, y2 = p2
    if x1 == x2 and (y1 + y2) % prime == 0:
        return None
    if x1 != x2:
        slope = (y2 - y1) * pow((x2 - x1) % prime, -1, prime) % prime
    else:
        slope = (3 * x1 * x1 + a) * pow((2 * y1) % prime, -1, prime) % prime
    x = (slope * slope - x1 - x2) % prime
    return (x, (slope * (x1 - x) - y1) % prime)


def splitmix(state):
    state = (state + 0x9E3779B97F4A7C15) & MASK64
    z = ((state ^ (state >> 30)) * 0xBF58476D1CE4E5B9) & MASK64
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & MASK64
    return state, z ^ (z >> 31)


def residue_rank(rows, modulus):
    pivots = {}
    flags = []
    for original in rows:
        row = original[:]
        independent = False
        for col in range(len(row)):
            coefficient = row[col]
            if coefficient == 0:
                continue
            if col in pivots:
                row = [(v - coefficient * w) % modulus for v, w in zip(row, pivots[col])]
            else:
                inv = pow(coefficient, -1, modulus)
                pivots[col] = [(v * inv) % modulus for v in row]
                independent = True
                break
        flags.append(independent)
    return flags, len(pivots)


def main():
    if len(sys.argv) != 5:
        raise SystemExit("usage: verify_distinct.py fixture.json transcript.jsonl result.json verdict.json")
    fixture_path, transcript_path, result_path, verdict_path = map(Path, sys.argv[1:])
    fixture_data = fixture_path.read_bytes()
    transcript_data = transcript_path.read_bytes()
    result_data = result_path.read_bytes()
    fixture = json.loads(fixture_data)
    result = json.loads(result_data)
    records = [json.loads(line) for line in transcript_data.splitlines()]
    assert result["schema"] == "ordinary-k5-rankfree/distinct-result-v1"
    assert result["fixture_sha256"] == sha(fixture_data)
    assert result["transcript_sha256"] == sha(transcript_data)
    assert result["source_sha256"] == sha(Path(__file__).with_name("run_distinct.py").read_bytes())
    assert result["protocol_sha256"] == sha(Path(__file__).with_name("DISTINCT_PROTOCOL.md").read_bytes())
    p, a, b, q = (fixture[key] for key in ("p", "a", "b", "order"))
    assert (p, a, b, q) == tuple(result[key] for key in ("p", "a", "b", "q"))
    assert is_prime(p) and is_prime(q) and p > 3
    discriminant = (-16 * (4 * a**3 + 27 * b**2)) % p
    j = (1728 * 4 * a**3 * pow((4 * a**3 + 27 * b**2) % p, -1, p)) % p
    assert result["discriminant"] == discriminant != 0
    assert result["j"] == j and j not in (0, 1728 % p)
    generator, target = tuple(fixture["generator"]), tuple(fixture["target"])
    assert generator[1] ** 2 % p == (generator[0] ** 3 + a * generator[0] + b) % p
    assert target[1] ** 2 % p == (target[0] ** 3 + a * target[0] + b) % p

    # Build the entire group using a different route from the producer's x/y scan.
    multiples = [None]
    for _ in range(q):
        multiples.append(add(multiples[-1], generator, p, a))
    assert multiples[-1] is None
    assert len(set(multiples[:-1])) == q
    scalar_of = {point: k for k, point in enumerate(multiples[:-1])}
    assert target in scalar_of
    target_scalar = scalar_of[target]
    assert result["group_order"] == q and result["trace"] == p + 1 - q
    assert result["trace"] % p != 0
    for x in range(p):
        for y in range(p):
            if y * y % p == (x**3 + a * x + b) % p:
                assert (x, y) in scalar_of

    x_bound = min(x for x in range(1, p + 1) if x**5 >= p)
    assert result["m"] == 5 and result["x_bound"] == x_bound
    base = sorted(
        (point[0], int(point[1] > (p - 1) // 2), point, scalar)
        for point, scalar in scalar_of.items()
        if point is not None and point[0] < x_bound
    )
    assert result["factor_base"] == [[x, sign, *point] for x, sign, point, _ in base]
    assert len(base) ** 5 == result["tuple_attempts"]
    labels = [(x, sign) for x, sign, _, _ in base]
    label_index = {label: i for i, label in enumerate(labels)}

    table = {}
    generic = 0
    for indices in itertools.product(range(len(base)), repeat=5):
        partial = 0
        valid = True
        for position, i in enumerate(indices):
            _, _, point, scalar = base[i]
            if position and (partial == 0 or multiples[partial][0] == point[0]):
                valid = False
                break
            partial = (partial + scalar) % q
        if not valid or partial == 0:
            continue
        generic += 1
        table.setdefault(multiples[partial], indices)
    assert generic == result["generic_tuples"]
    assert len(table) == result["covered_points"]
    table_list = [[x, y, [list(labels[i]) for i in table[(x, y)]]] for x, y in sorted(table)]
    assert len(canonical(table_list)) == result["table_bytes"]
    assert sha(canonical(table_list)) == result["table_sha256"]

    seed = 0x7033315F6D340101
    record_at = 0
    seen_query_points = set()
    duplicate_points_skipped = 0
    for query in range(1, result["queries"] + 1):
        seed, aword = splitmix(seed)
        seed, bword = splitmix(seed)
        alpha, beta = aword % q, bword % q
        point = multiples[(alpha + beta * target_scalar) % q]
        if point is None:
            continue
        if point in seen_query_points:
            duplicate_points_skipped += 1
            continue
        seen_query_points.add(point)
        if point not in table:
            continue
        assert record_at < len(records), f"missing successful query {query}"
        record = records[record_at]
        assert record["query"] == query and record["alpha"] == alpha and record["beta"] == beta
        assert record["result"] == list(point)
        expected_labels = [list(labels[i]) for i in table[point]]
        assert record["labels"] == expected_labels
        row = [0] * len(base)
        for label in record["labels"]:
            row[label_index[tuple(label)]] += 1
        assert record["row"] == row
        assert sum(row[i] * base[i][3] for i in range(len(base))) % q == (alpha + beta * target_scalar) % q
        record_at += 1
    assert record_at == len(records) == result["successful_rows"]
    assert len(seen_query_points) == result["unique_query_points"]
    assert duplicate_points_skipped == result["duplicate_points_skipped"]
    assert len({tuple(record["result"]) for record in records}) == len(records)
    flags, rank = residue_rank([record["row"] for record in records], q)
    assert flags == [record["independent"] for record in records]
    assert result["independent_rows"] == rank
    assert result["dependencies"] == len(records) - rank
    certificate = result["dependency_certificate"]
    if result["stop_reason"] == "recovered":
        assert certificate is not None and result["recovered_scalar"] is not None
        assert records and records[-1]["independent"] is False
        weights = certificate["weights"]
        assert weights and all(0 <= i < len(records) and 0 < weight < q for i, weight in weights)
        assert len({i for i, _ in weights}) == len(weights)
        assert len({tuple(records[i]["result"]) for i, _ in weights}) >= 2
        assert all(sum(weight * records[i]["row"][col] for i, weight in weights) % q == 0 for col in range(len(base)))
        aa = sum(weight * records[i]["alpha"] for i, weight in weights) % q
        bb = sum(weight * records[i]["beta"] for i, weight in weights) % q
        assert certificate["tags"] == [aa, bb] and bb != 0
        d = (-aa * pow(bb, -1, q)) % q
        assert d == target_scalar == result["recovered_scalar"]
    else:
        assert result["stop_reason"] in ("max_queries", "wall_cap")
        assert certificate is None and result["recovered_scalar"] is None
    assert result["cold_wall_ms"] >= result["build_ms"] >= 0
    assert result["cold_cpu_ms"] >= 0 and result["peak_rss_kib"] > 0
    assert result["group_additions"] > 0 and result["scalar_calls"] > 0
    assert 0 < result["queries"] <= min(fixture["max_queries"], 10_000)
    if result["stop_reason"] == "max_queries":
        assert result["queries"] == min(fixture["max_queries"], 10_000)
    verdict = {
        "schema": "ordinary-k5-rankfree/distinct-verification-v1",
        "verdict": "PASS",
        "fixture_sha256": sha(fixture_data),
        "source_sha256": sha(Path(__file__).with_name("run_distinct.py").read_bytes()),
        "verifier_sha256": sha(Path(__file__).read_bytes()),
        "transcript_sha256": sha(transcript_data),
        "result_sha256": sha(result_data),
        "rows_replayed": len(records),
        "covered_points": len(table),
        "independent_rank": rank,
        "recovered_scalar": result["recovered_scalar"],
    }
    verdict_path.write_bytes(json.dumps(verdict, sort_keys=True, indent=2).encode() + b"\n")
    print(json.dumps(verdict, sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
