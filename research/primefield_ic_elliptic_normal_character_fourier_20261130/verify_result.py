#!/usr/bin/env python3
"""Separately structured exact verifier for character-Fourier Protocol 010."""

import argparse
import copy
import hashlib
import itertools
import json
import math
import struct
from fractions import Fraction

import sympy

PROTOCOL = "PRIMEFIELD-IC-ELLIPTIC-NORMAL-CHARACTER-FOURIER-010"
SCHEMA = "primefield-ic-elliptic-normal-character-fourier/v1"
MASTER_HEX = "62db4d83005ec2a67d43651ced1b919b2ddf28dfb7e9c4fd490bcff9d8dc537e"
MASTER_LABEL = "isogeny-labs/crypto/primefield-ic/elliptic-normal-character-fourier/010/2026-11-30/v1"
TARGET_MASTER = bytes.fromhex("cdc27cba94a574af70eeaf4effdb2dab1efccf9eef907db1159fd7806bbf85cc")
MASK = (1 << 64) - 1
CONTROL_COUNT = 32
FIXTURES = (
    ("legacy", 31, 5, 10, (5, 10)),
    ("legacy", 61, 6, 29, (5, 10)),
    ("legacy", 101, 8, 15, (5, 10)),
    ("oos", 41, 1, 1, (20, 40)),
    ("oos", 181, 1, 1, (20,)),
    ("oos", 241, 1, 1, (20, 40)),
)
INF = None


class Reject(Exception):
    pass


def require(condition, message):
    if not condition:
        raise Reject(message)


class SplitMix64:
    def __init__(self, seed):
        self.state = seed

    def next(self):
        self.state = (self.state + 0x9E3779B97F4A7C15) & MASK
        value = self.state
        value = ((value ^ (value >> 30)) * 0xBF58476D1CE4E5B9) & MASK
        value = ((value ^ (value >> 27)) * 0x94D049BB133111EB) & MASK
        return value ^ (value >> 31)


def rhs(x, p, a, b):
    return (x**3 + a * x + b) % p


def add_points(left, right, p, a):
    if left is INF:
        return right
    if right is INF:
        return left
    x1, y1 = left
    x2, y2 = right
    if x1 == x2 and (y1 + y2) % p == 0:
        return INF
    if left == right:
        if y1 == 0:
            return INF
        slope = (3 * x1 * x1 + a) * pow(2 * y1, -1, p) % p
    else:
        slope = (y2 - y1) * pow(x2 - x1, -1, p) % p
    x3 = (slope * slope - x1 - x2) % p
    return x3, (slope * (x1 - x3) - y1) % p


def point_sum(points, ids, p, a):
    total = INF
    for index in ids:
        total = add_points(total, points[index], p, a)
    return total


def factor_base(p, a, b, n):
    points = []
    valid = []
    for x in range(1, p):
        if pow(x, n, p) != 1:
            continue
        ys = [y for y in range(p) if y * y % p == rhs(x, p, a, b)]
        if ys:
            valid.append(x)
            points.extend((x, y) for y in ys)
    return sorted(points), valid


def child_seed(p, n, arm):
    message = (
        b"elliptic-normal-section/target/v1\0"
        + TARGET_MASTER
        + struct.pack(">QQ", p, n)
        + arm.encode()
    )
    return int.from_bytes(hashlib.sha256(message).digest()[:8], "big")


def derive_target(p, a, b, n, arm, base):
    seed = child_seed(p, n, arm)
    rng = SplitMix64(seed)
    if arm == "fresh":
        for _ in range(1_000_000):
            x = rng.next() % p
            if x and pow(x, n, p) == 1:
                continue
            ys = [y for y in range(p) if y * y % p == rhs(x, p, a, b)]
            if not ys:
                continue
            y = ys[0]
            if y and (rng.next() & 1):
                y = (-y) % p
            return (x, y), [], seed
    else:
        for _ in range(1_000_000):
            ids = []
            xs = set()
            while len(ids) < 4:
                index = rng.next() % len(base)
                if base[index][0] not in xs:
                    ids.append(index)
                    xs.add(base[index][0])
            target = point_sum(base, ids, p, a)
            if target is INF or (target[0] and pow(target[0], n, p) == 1):
                continue
            return target, sorted(ids), seed
    raise Reject("target derivation")


def prime_divisors(value):
    out = []
    candidate = 2
    while candidate * candidate <= value:
        if value % candidate == 0:
            out.append(candidate)
            while value % candidate == 0:
                value //= candidate
        candidate += 1
    if value > 1:
        out.append(value)
    return out


def primitive_root_of_order(p, n):
    for value in range(2, p):
        if pow(value, n, p) == 1 and all(
            pow(value, n // divisor, p) != 1 for divisor in prime_divisors(n)
        ):
            return value
    raise Reject("primitive root")


def is_affine(row):
    n = len(row)
    return any(
        math.gcd(a, n) == 1
        and all(row[i] == (a * i + b) % n for i in range(n))
        for a in range(n)
        for b in range(n)
    )


def control_permutations(n):
    accepted = []
    seen = set()
    serial = 0
    master = bytes.fromhex(MASTER_HEX)
    while len(accepted) < CONTROL_COUNT:
        digest = hashlib.sha256(master + f"/perm/{n}/{serial}".encode()).digest()
        rng = SplitMix64(int.from_bytes(digest[:8], "big"))
        row = list(range(n))
        for j in reversed(range(1, n)):
            k = rng.next() % (j + 1)
            row[j], row[k] = row[k], row[j]
        key = tuple(row)
        if key not in seen and not is_affine(row):
            seen.add(key)
            accepted.append(row)
        serial += 1
    return accepted


def permutation_hash(rows):
    return hashlib.sha256(json.dumps(rows, separators=(",", ":")).encode()).hexdigest()


def witness_hash(rows):
    encoded = sorted(set(",".join(map(str, sorted(row))) + "," for row in rows))
    return hashlib.sha256("".join(row + "\n" for row in encoded).encode()).hexdigest()


def enumerate_witnesses(base, target, p, a):
    found = []
    for ids in itertools.combinations(range(len(base)), 4):
        if len({base[index][0] for index in ids}) != 4:
            continue
        if point_sum(base, ids, p, a) == target:
            found.append(ids)
    return found


def spectral_rank(vector):
    n = len(vector)
    x = sympy.symbols("x")
    signal = sympy.Poly(sum(value * x**i for i, value in enumerate(vector)), x, domain=sympy.QQ)
    cycle = sympy.Poly(x**n - 1, x, domain=sympy.QQ)
    return n - sympy.degree(sympy.gcd(signal, cycle))


def median(values):
    values = sorted(Fraction(value) for value in values)
    middle = len(values) // 2
    return values[middle] if len(values) % 2 else (values[middle - 1] + values[middle]) / 2


def fraction_row(value):
    value = Fraction(value)
    return {"numerator": value.numerator, "denominator": value.denominator}


def vectors(n, multiplicity, point_exponents, witnesses, labeling):
    capacity = [0] * n
    for roots in itertools.combinations(sorted(multiplicity), 4):
        bucket = sum(labeling[root] for root in roots) % n
        capacity[bucket] += math.prod(multiplicity[root] for root in roots)
    witness = [0] * n
    for ids in witnesses:
        roots = {point_exponents[index] for index in ids}
        require(len(roots) == 4, "repeated witness root")
        witness[sum(labeling[root] for root in roots) % n] += 1
    total_capacity = sum(capacity)
    total_witness = len(witnesses)
    residual = [total_capacity * witness[i] - total_witness * capacity[i] for i in range(n)]
    require(sum(residual) == 0, "residual mass")
    return capacity, witness, residual


def reconstruct_cell(panel, p, a, b, n, arm, controls):
    require((4 * a**3 + 27 * b**2) % p != 0, "singular")
    base, valid = factor_base(p, a, b, n)
    require(len(valid) >= 4, "small base")
    target, planted, seed = derive_target(p, a, b, n, arm, base)
    zeta = primitive_root_of_order(p, n)
    exponent_of = {pow(zeta, exponent, p): exponent for exponent in range(n)}
    point_exponents = [exponent_of[x] for x, _ in base]
    multiplicity = {}
    for exponent in point_exponents:
        multiplicity[exponent] = multiplicity.get(exponent, 0) + 1
    witnesses = enumerate_witnesses(base, target, p, a)
    planted_replayed = None
    if arm == "planted":
        planted_replayed = point_sum(base, planted, p, a) == target
        require(planted_replayed and tuple(planted) in witnesses, "planted")
    capacity, witness, residual = vectors(
        n, multiplicity, point_exponents, witnesses, list(range(n))
    )
    native_rank = int(spectral_rank(residual))
    control_ranks = []
    for labeling in controls:
        _, _, control_residual = vectors(
            n, multiplicity, point_exponents, witnesses, labeling
        )
        control_ranks.append(int(spectral_rank(control_residual)))
    positive = [1 if n % 2 or c % 2 == 0 else -1 for c in range(n)]
    positive_rank = int(spectral_rank(positive))
    require(positive_rank == 1, "positive")
    control_median = median(control_ranks)
    total_capacity = sum(capacity)
    return {
        "panel": panel,
        "p": p,
        "a": a,
        "b": b,
        "n": n,
        "arm": arm,
        "target": list(target),
        "target_seed": seed,
        "planted_ids": planted,
        "planted_replayed": planted_replayed,
        "primitive_root": zeta,
        "base_points": len(base),
        "base_x": len(valid),
        "lifting_exponents": sorted(multiplicity),
        "point_multiplicities": [multiplicity[i] for i in sorted(multiplicity)],
        "capacity_total": total_capacity,
        "witness_count": len(witnesses),
        "witness_hash": witness_hash(witnesses),
        "capacity": capacity,
        "witness_buckets": witness,
        "residual": residual,
        "residual_mass": sum(residual),
        "eligible": 0 < len(witnesses) < total_capacity,
        "native_rank": native_rank,
        "native_rank_ratio": fraction_row(Fraction(native_rank, n - 1)),
        "control_ranks": control_ranks,
        "control_q10": sorted(control_ranks)[3],
        "control_median": fraction_row(control_median),
        "native_to_control_median": (
            fraction_row(Fraction(native_rank, 1) / control_median)
            if control_median else None
        ),
        "positive_rank": positive_rank,
    }


def decision(cells):
    eligible = [cell for cell in cells if cell["panel"] == "oos" and cell["eligible"]]
    advantages = sum(cell["native_rank"] < cell["control_q10"] for cell in eligible)
    ratios = [Fraction(cell["native_rank"], cell["n"] - 1) for cell in eligible]
    comparisons = [
        Fraction(cell["native_rank"] * cell["control_median"]["denominator"],
                 cell["control_median"]["numerator"])
        for cell in eligible if cell["control_median"]["numerator"]
    ]
    enough = len(eligible) >= 5
    compact = (
        enough
        and all(cell["native_rank"] <= cell["n"] // 2 for cell in eligible)
        and median(ratios) <= Fraction(1, 2)
        and advantages * 5 >= 4 * len(eligible)
    )
    dense = (
        enough
        and len(comparisons) == len(eligible)
        and all(Fraction(cell["native_rank"], cell["n"] - 1) >= Fraction(3, 4)
                for cell in eligible)
        and median(comparisons) >= Fraction(19, 20)
        and advantages * 5 <= len(eligible)
    )
    label = (
        "CHARACTER_FOURIER_COMPACT_ADVANCE" if compact
        else "CHARACTER_FOURIER_DENSE_STOP" if dense
        else "CHARACTER_FOURIER_INCONCLUSIVE"
    )
    return label, {
        "oos_eligible_cells": len(eligible),
        "oos_native_below_q10": advantages,
        "median_oos_native_rank_ratio": fraction_row(median(ratios)) if ratios else None,
        "median_oos_native_to_control_median": (
            fraction_row(median(comparisons)) if comparisons else None
        ),
    }


def expected_document():
    controls = {}
    cells = []
    for panel, p, a, b, sizes in FIXTURES:
        for n in sizes:
            controls.setdefault(n, control_permutations(n))
            for arm in ("fresh", "planted"):
                cells.append(reconstruct_cell(panel, p, a, b, n, arm, controls[n]))
    label, summary = decision(cells)
    return {
        "schema": SCHEMA,
        "protocol_id": PROTOCOL,
        "master_label": MASTER_LABEL,
        "master_seed_hex": MASTER_HEX,
        "control_count": CONTROL_COUNT,
        "permutation_hashes": {str(n): permutation_hash(rows) for n, rows in sorted(controls.items())},
        "cells": cells,
        "summary": summary,
        "decision": label,
    }


def verify(document, expected):
    require(document == expected, "document mismatch")


def mutation_suite(document, expected):
    mutations = []
    cases = []
    names = ["target", "permutation", "witness", "capacity", "residual", "rank", "positive", "decision"]
    for name in names:
        altered = copy.deepcopy(document)
        if name == "target":
            altered["cells"][0]["target"][0] ^= 1
        elif name == "permutation":
            altered["permutation_hashes"]["5"] = "0" * 64
        elif name == "witness":
            altered["cells"][0]["witness_count"] += 1
        elif name == "capacity":
            altered["cells"][0]["capacity"][0] += 1
        elif name == "residual":
            altered["cells"][0]["residual"][0] += 1
        elif name == "rank":
            altered["cells"][0]["native_rank"] += 1
        elif name == "positive":
            altered["cells"][0]["positive_rank"] = 0
        else:
            altered["decision"] = "INVALID_EXPERIMENT"
        cases.append((name, altered))
    for name, altered in cases:
        try:
            verify(altered, expected)
        except Reject:
            mutations.append(name)
    require(mutations == names, "mutation suite")
    return mutations


def selftest():
    assert spectral_rank([1, 1, 1, 1, 1]) == 1
    assert spectral_rank([1, -1] * 5) == 1
    assert spectral_rank([1, 0, 0, 0, 0]) == 5
    assert len(control_permutations(20)) == CONTROL_COUNT
    print("character Fourier verifier selftest: pass")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("result", nargs="?")
    parser.add_argument("--mutations", action="store_true")
    parser.add_argument("--selftest", action="store_true")
    args = parser.parse_args()
    if args.selftest:
        selftest()
        return
    require(args.result, "result path")
    with open(args.result, encoding="utf-8") as handle:
        document = json.load(handle)
    expected = expected_document()
    verify(document, expected)
    rejected = mutation_suite(document, expected) if args.mutations else []
    print(json.dumps({
        "status": "VERIFIED",
        "cells": len(expected["cells"]),
        "witnesses": sum(cell["witness_count"] for cell in expected["cells"]),
        "mutations_rejected": rejected,
        "decision": expected["decision"],
    }, sort_keys=True, separators=(",", ":")))


if __name__ == "__main__":
    try:
        main()
    except (Reject, ValueError, KeyError, TypeError, AssertionError) as error:
        raise SystemExit(f"verification failed: {error}")
