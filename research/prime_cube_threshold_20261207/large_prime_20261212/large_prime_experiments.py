#!/usr/bin/env python3
"""Synthetic one-large-prime and two-sum-lifting controls.

This is a small-curve correctness/rank experiment, not an asymptotic benchmark
and not an attack on a production curve. All witnesses are brute-forced.
"""

import argparse
import json
import random
import statistics
from pathlib import Path

P = 10007
A = 4
CURVE_B = 29
N = 9839
SECRET = 123456789 % N
SMALL_X = 10


def inv(a, p=P):
    return pow(a % p, p - 2, p)


def add(Pt, Q):
    if Pt is None:
        return Q
    if Q is None:
        return Pt
    x, y = Pt
    u, v = Q
    if x == u and (y + v) % P == 0:
        return None
    if Pt == Q:
        if y == 0:
            return None
        slope = ((3 * x * x + A) * inv(2 * y)) % P
    else:
        slope = ((v - y) * inv(u - x)) % P
    w = (slope * slope - x - u) % P
    return w, (slope * (x - w) - y) % P


def neg(Pt):
    return None if Pt is None else (Pt[0], -Pt[1] % P)


def sub(Pt, Q):
    return add(Pt, neg(Q))


def mul(k, Pt):
    out = None
    while k:
        if k & 1:
            out = add(out, Pt)
        Pt = add(Pt, Pt)
        k >>= 1
    return out


def rref(rows, modulus=N):
    matrix = [[z % modulus for z in row] for row in rows]
    pivot_columns = []
    r = 0
    width = len(matrix[0]) if matrix else 0
    for c in range(width):
        pivot = next((i for i in range(r, len(matrix)) if matrix[i][c]), None)
        if pivot is None:
            continue
        matrix[r], matrix[pivot] = matrix[pivot], matrix[r]
        scale = inv(matrix[r][c], modulus)
        matrix[r] = [(v * scale) % modulus for v in matrix[r]]
        for i in range(len(matrix)):
            if i != r and matrix[i][c]:
                scale = matrix[i][c]
                matrix[i] = [
                    (matrix[i][j] - scale * matrix[r][j]) % modulus
                    for j in range(width)
                ]
        pivot_columns.append(c)
        r += 1
        if r == len(matrix):
            break
    return matrix, pivot_columns


def recover_target(rows):
    """Recover the target iff x is unique on the affine right-kernel slice.

    Collision rows have zero small-coefficient sum, hence a global shift of
    all factor-base logarithms is an unavoidable kernel direction. Requiring
    nullity one would therefore be wrong. The target is determined exactly
    when every kernel vector with first coordinate zero also has second
    coordinate zero, and all nonzero-first-coordinate ratios agree.
    """
    if not rows:
        return {"rank": 0, "recovered": False, "target_determined": False}
    matrix, pivots = rref(rows)
    rank = len(pivots)
    width = len(rows[0])
    free_columns = [c for c in range(width) if c not in pivots]
    basis = []
    for free in free_columns:
        vector = [0] * width
        vector[free] = 1
        for i in range(len(pivots) - 1, -1, -1):
            pivot = pivots[i]
            vector[pivot] = (-sum(matrix[i][j] * vector[j] for j in range(width))) % N
        basis.append(vector)
    anchor = next((v for v in basis if v[0]), None)
    if anchor is None:
        return {"rank": rank, "recovered": False, "target_determined": False}
    candidate = (anchor[1] * inv(anchor[0], N)) % N
    determined = True
    for vector in basis:
        if vector[0] == 0:
            if vector[1] != 0:
                determined = False
        elif (vector[1] * inv(vector[0], N)) % N != candidate:
            determined = False
    return {
        "rank": rank,
        "nullity": len(basis),
        "target_determined": determined,
        "recovered": determined and candidate == SECRET,
    }


def row_is_valid(row, factor_logs):
    return (
        row[0]
        + row[1] * SECRET
        - sum(row[i + 2] * factor_logs[i] for i in range(len(factor_logs)))
    ) % N == 0


def build_instance():
    roots = {}
    for y in range(P):
        roots.setdefault((y * y) % P, []).append(y)
    points = []
    for x in range(P):
        rhs = (x**3 + A * x + CURVE_B) % P
        for y in roots.get(rhs, []):
            points.append((x, y))
    assert len(points) + 1 == N
    assert all(N % d for d in range(2, int(N**0.5) + 1))
    generator = next(Pt for Pt in points if mul(2, Pt) is not None)
    multiples = [None] * N
    logs = {}
    current = None
    for i in range(1, N):
        current = add(current, generator)
        multiples[i] = current
        logs[current] = i
    assert mul(N, generator) is None
    factor_base = sorted(Pt for Pt in points if Pt[0] < SMALL_X)
    assert len(factor_base) == 8
    factor_logs = [logs[Pt] for Pt in factor_base]
    index = {Pt: i for i, Pt in enumerate(factor_base)}
    pairs = []
    for P1 in factor_base:
        for P2 in factor_base:
            coeff = [0] * len(factor_base)
            coeff[index[P1]] = (coeff[index[P1]] + 1) % N
            coeff[index[P2]] = (coeff[index[P2]] + 1) % N
            pairs.append((P1, P2, add(P1, P2), coeff))
    pairs.sort(key=lambda item: (item[0], item[1]))
    triples = []
    for P1, P2, pair_sum, pair_coeff in pairs:
        for P3 in factor_base:
            coeff = pair_coeff.copy()
            coeff[index[P3]] = (coeff[index[P3]] + 1) % N
            triples.append((P1, P2, P3, add(pair_sum, P3), coeff))
    triples.sort(key=lambda item: (item[0], item[1], item[2]))
    return multiples, factor_base, factor_logs, pairs, triples


def collision_rows(raw, factor_logs):
    buckets = {}
    for record in raw:
        buckets.setdefault(record[4], []).append(record)
    pair_count = sum(len(v) * (len(v) - 1) // 2 for v in buckets.values())
    rows = []
    for records in buckets.values():
        for other in records[1:]:
            base = records[0]
            row = [
                (base[0] - other[0]) % N,
                (base[1] - other[1]) % N,
            ] + [(base[5][j] - other[5][j]) % N for j in range(len(factor_logs))]
            assert row_is_valid(row, factor_logs)
            rows.append(row)
    return len(buckets), pair_count, rows


def large_prime_trial(seed, large_bound, rule, attempts, context):
    multiples, factor_base, factor_logs, pairs, triples = context
    rng = random.Random(seed)
    raw = []
    for _ in range(attempts):
        a = rng.randrange(N)
        b = rng.randrange(N)
        target = multiples[(a + b * SECRET) % N]
        if target is None:
            continue
        witnesses = []
        for P1, P2, pair_sum, coeff in pairs:
            large = sub(target, pair_sum)
            if large is not None and SMALL_X <= large[0] < large_bound:
                witnesses.append((P1, P2, large, coeff))
        if not witnesses:
            continue
        if rule == "uniform":
            chosen = rng.choice(witnesses)
        elif rule == "lex":
            chosen = witnesses[0]
        elif rule == "minlarge":
            chosen = min(witnesses, key=lambda w: (w[2], w[0], w[1]))
        else:
            raise ValueError(rule)
        raw.append((a, b, *chosen))
    unique, pair_count, rows = collision_rows(raw, factor_logs)
    generic_rows = [row for row in rows if not any(row[2:]) and row[1] != 0]
    for row in generic_rows:
        assert (-row[0] * inv(row[1], N)) % N == SECRET
    nontrivial_rows = [row for row in rows if any(row[2:])]
    verdict = recover_target(rows)
    nontrivial_verdict = recover_target(nontrivial_rows)
    anchor = None
    for _ in range(1000):
        a = rng.randrange(N)
        b = rng.randrange(N)
        target = multiples[(a + b * SECRET) % N]
        if target is None:
            continue
        for P1, P2, P3, triple_sum, coeff in triples:
            if triple_sum == target:
                anchor = [a, b] + coeff
                break
        if anchor is not None:
            break
    assert anchor is not None
    assert sum(anchor[2:]) % N == 3
    assert row_is_valid(anchor, factor_logs)
    anchored_verdict = recover_target(nontrivial_rows + [anchor])
    return {
        "raw": len(raw),
        "unique_large": unique,
        "collision_pairs": pair_count,
        "collision_rows": len(rows),
        "generic_target_rows": len(generic_rows),
        "nontrivial_factor_rows": len(nontrivial_rows),
        "rank": verdict["rank"],
        "nullity": verdict.get("nullity"),
        "target_determined": verdict.get("target_determined", False),
        "recovered": verdict["recovered"],
        "nontrivial_rank": nontrivial_verdict["rank"],
        "nontrivial_recovered": nontrivial_verdict["recovered"],
        "anchored_rank": anchored_verdict["rank"],
        "anchored_nullity": anchored_verdict.get("nullity"),
        "anchored_recovered": anchored_verdict["recovered"],
        "all_rows_valid": True,
    }


def build_two_sumset(factor_base):
    """Store every unordered pair representation, including repeated points."""
    table = {}
    for i, P1 in enumerate(factor_base):
        for j in range(i, len(factor_base)):
            P2 = factor_base[j]
            large = add(P1, P2)
            if large is None:
                continue
            coeff = [0] * len(factor_base)
            coeff[i] = (coeff[i] + 1) % N
            coeff[j] = (coeff[j] + 1) % N
            table.setdefault(large, []).append((P1, P2, coeff))
    return table


def two_sum_trial(seed, rule, attempts, context, sumset):
    multiples, factor_base, factor_logs, pairs, _ = context
    rng = random.Random(seed)
    rows = []
    witness_counts = []
    for _ in range(attempts):
        a = rng.randrange(N)
        b = rng.randrange(N)
        target = multiples[(a + b * SECRET) % N]
        if target is None:
            continue
        witnesses = []
        for P1, P2, pair_sum, coeff in pairs:
            large = sub(target, pair_sum)
            for P3, P4, large_coeff in sumset.get(large, []):
                total = [(coeff[i] + large_coeff[i]) % N for i in range(len(coeff))]
                witnesses.append(((P1, P2, P3, P4), total))
        witness_counts.append(len(witnesses))
        if not witnesses:
            continue
        if rule == "uniform":
            chosen = rng.choice(witnesses)
        elif rule == "lex":
            chosen = min(witnesses, key=lambda w: w[0])
        else:
            raise ValueError(rule)
        row = [a, b] + chosen[1]
        assert row_is_valid(row, factor_logs)
        rows.append(row)
    verdict = recover_target(rows)
    return {
        "successful": len(rows),
        "mean_witnesses_per_attempt": statistics.mean(witness_counts),
        "rank": verdict["rank"],
        "nullity": verdict.get("nullity"),
        "target_determined": verdict.get("target_determined", False),
        "recovered": verdict["recovered"],
        "all_rows_valid": True,
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--attempts", type=int, default=600)
    parser.add_argument("--repetitions", type=int, default=5)
    parser.add_argument("--summary", action="store_true", help="omit run-level records")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    context = build_instance()
    _, factor_base, _, _, _ = context
    results = {
        "scope": "synthetic brute-force controls; no asymptotic or production-security claim",
        "field": P,
        "curve": [A, CURVE_B],
        "group_order": N,
        "factor_base_size": len(factor_base),
        "ordinary_full_relation_rank": len(factor_base) + 1,
        "collision_gauge_max_rank": len(factor_base),
        "attempts": args.attempts,
        "repetitions": args.repetitions,
        "large_prime_grid": [],
        "two_sum_lifting": {},
    }
    for large_bound in (512, 1024, 2048, 4096, P):
        for rule in ("uniform", "lex", "minlarge"):
            runs = [
                large_prime_trial(
                    1000003 * large_bound + 9176 * rep + 31 * len(rule),
                    large_bound,
                    rule,
                    args.attempts,
                    context,
                )
                for rep in range(args.repetitions)
            ]
            results["large_prime_grid"].append({
                "large_bound": large_bound,
                "rule": rule,
                "runs": runs,
                "mean_rank": statistics.mean(run["rank"] for run in runs),
                "mean_nontrivial_rank": statistics.mean(run["nontrivial_rank"] for run in runs),
                "mean_anchored_rank": statistics.mean(run["anchored_rank"] for run in runs),
                "mean_generic_target_rows": statistics.mean(run["generic_target_rows"] for run in runs),
                "mean_collision_pairs": statistics.mean(run["collision_pairs"] for run in runs),
                "recovery_count": sum(run["recovered"] for run in runs),
                "nontrivial_recovery_count": sum(run["nontrivial_recovered"] for run in runs),
                "anchored_recovery_count": sum(run["anchored_recovered"] for run in runs),
            })
    sumset = build_two_sumset(factor_base)
    results["two_sum_lifting"] = {
        "sumset_size": len(sumset),
        "stored_representations": sum(len(v) for v in sumset.values()),
        "rules": {},
    }
    for rule in ("uniform", "lex"):
        runs = [
            two_sum_trial(700001 + 7919 * rep + 101 * len(rule), rule, args.attempts, context, sumset)
            for rep in range(args.repetitions)
        ]
        results["two_sum_lifting"]["rules"][rule] = {
            "runs": runs,
            "mean_successful": statistics.mean(run["successful"] for run in runs),
            "mean_rank": statistics.mean(run["rank"] for run in runs),
            "recovery_count": sum(run["recovered"] for run in runs),
        }
    if args.summary:
        for cell in results["large_prime_grid"]:
            del cell["runs"]
        for rule_results in results["two_sum_lifting"]["rules"].values():
            del rule_results["runs"]
    text = json.dumps(results, indent=2, sort_keys=True) + "\n"
    if args.output:
        args.output.write_text(text, encoding="utf-8")
    print(text, end="")


if __name__ == "__main__":
    main()
