#!/usr/bin/env python3
"""Producer for the frozen all-coset character-Fourier Protocol 010."""

import argparse
import hashlib
import importlib.util
import itertools
import json
import math
from fractions import Fraction
from pathlib import Path

PROTOCOL = "PRIMEFIELD-IC-ELLIPTIC-NORMAL-CHARACTER-FOURIER-010"
SCHEMA = "primefield-ic-elliptic-normal-character-fourier/v1"
MASTER_HEX = "62db4d83005ec2a67d43651ced1b919b2ddf28dfb7e9c4fd490bcff9d8dc537e"
MASTER_LABEL = "isogeny-labs/crypto/primefield-ic/elliptic-normal-character-fourier/010/2026-11-30/v1"
LEGACY = ((31, 5, 10, (5, 10)), (61, 6, 29, (5, 10)), (101, 8, 15, (5, 10)))
OOS = ((41, 1, 1, (20, 40)), (181, 1, 1, (20,)), (241, 1, 1, (20, 40)))
CONTROL_COUNT = 32


def load_geometry():
    path = Path(__file__).parents[1] / "primefield_ic_elliptic_normal_secant_20261130" / "verify.py"
    spec = importlib.util.spec_from_file_location("section004", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


G = load_geometry()


def prime_divisors(value):
    factors = []
    candidate = 2
    while candidate * candidate <= value:
        if value % candidate == 0:
            factors.append(candidate)
            while value % candidate == 0:
                value //= candidate
        candidate += 1
    if value > 1:
        factors.append(value)
    return factors


def primitive_root_of_order(p, n):
    for value in range(2, p):
        if pow(value, n, p) == 1 and all(
            pow(value, n // q, p) != 1 for q in prime_divisors(n)
        ):
            return value
    raise ValueError("primitive root absent")


def is_affine(permutation):
    n = len(permutation)
    for a in range(n):
        if math.gcd(a, n) != 1:
            continue
        for b in range(n):
            if all(permutation[i] == (a * i + b) % n for i in range(n)):
                return True
    return False


def permutations(n):
    accepted = []
    seen = set()
    serial = 0
    master = bytes.fromhex(MASTER_HEX)
    while len(accepted) < CONTROL_COUNT:
        label = f"/perm/{n}/{serial}".encode()
        seed = int.from_bytes(hashlib.sha256(master + label).digest()[:8], "big")
        rng = G.SplitMix64(seed)
        row = list(range(n))
        for j in range(n - 1, 0, -1):
            k = rng.next() % (j + 1)
            row[j], row[k] = row[k], row[j]
        key = tuple(row)
        if key not in seen and not is_affine(row):
            seen.add(key)
            accepted.append(row)
        serial += 1
    return accepted


def permutation_hash(rows):
    payload = json.dumps(rows, separators=(",", ":")).encode()
    return hashlib.sha256(payload).hexdigest()


def trim(poly):
    poly = list(poly)
    while len(poly) > 1 and poly[-1] == 0:
        poly.pop()
    return poly


def poly_divmod(left, right):
    left = trim(Fraction(x) for x in left)
    right = trim(Fraction(x) for x in right)
    if right == [0]:
        raise ZeroDivisionError
    quotient = [Fraction(0)] * max(1, len(left) - len(right) + 1)
    while left != [0] and len(left) >= len(right):
        degree = len(left) - len(right)
        factor = left[-1] / right[-1]
        quotient[degree] += factor
        for i, value in enumerate(right):
            left[degree + i] -= factor * value
        left = trim(left)
    return trim(quotient), trim(left)


def poly_gcd(left, right):
    left, right = trim(left), trim(right)
    while right != [0]:
        _, remainder = poly_divmod(left, right)
        left, right = right, remainder
    if left == [0]:
        return [Fraction(0)]
    scale = left[-1]
    return trim(Fraction(x) / scale for x in left)


def circulant_rank(vector):
    n = len(vector)
    xn_minus_one = [-1] + [0] * (n - 1) + [1]
    common = poly_gcd(list(vector), xn_minus_one)
    return n - (len(common) - 1)


def median(values):
    rows = sorted(Fraction(value) for value in values)
    middle = len(rows) // 2
    if len(rows) % 2:
        return rows[middle]
    return (rows[middle - 1] + rows[middle]) / 2


def fraction_row(value):
    value = Fraction(value)
    return {"numerator": value.numerator, "denominator": value.denominator}


def canonical_witness_hash(rows):
    return G.solution_hash(rows)


def exponent_data(base, p, n, zeta):
    lookup = {pow(zeta, i, p): i for i in range(n)}
    by_exponent = {}
    point_exponents = []
    for x, _ in base:
        exponent = lookup[x]
        point_exponents.append(exponent)
        by_exponent[exponent] = by_exponent.get(exponent, 0) + 1
    return point_exponents, by_exponent


def bucket_vectors(n, by_exponent, point_exponents, witnesses, labeling):
    capacity = [0] * n
    exponents = sorted(by_exponent)
    for roots in itertools.combinations(exponents, 4):
        bucket = sum(labeling[i] for i in roots) % n
        weight = math.prod(by_exponent[i] for i in roots)
        capacity[bucket] += weight
    witness = [0] * n
    for ids in witnesses:
        roots = {point_exponents[i] for i in ids}
        if len(roots) != 4:
            raise ValueError("witness has repeated root")
        bucket = sum(labeling[i] for i in roots) % n
        witness[bucket] += 1
    total_capacity = sum(capacity)
    total_witnesses = len(witnesses)
    residual = [
        total_capacity * witness[c] - total_witnesses * capacity[c]
        for c in range(n)
    ]
    if sum(residual) != 0:
        raise ValueError("residual mass")
    return capacity, witness, residual


def solve_cell(panel, p, a, b, n, arm, control_permutations):
    if (4 * a**3 + 27 * b**2) % p == 0:
        raise ValueError("singular curve")
    base, valid_x = G.factor_base(p, a, b, n)
    if len(valid_x) < 4:
        raise ValueError("factor base has fewer than four roots")
    target, planted, target_seed = G.derive_target(p, a, b, n, arm, base)
    if target is G.INF:
        raise ValueError("infinite target")
    zeta = primitive_root_of_order(p, n)
    point_exponents, by_exponent = exponent_data(base, p, n, zeta)
    witnesses = G.generic_witnesses(base, target, p, a)
    if any(G.point_sum(base, ids, p, a) != target for ids in witnesses):
        raise ValueError("witness replay")
    planted_replayed = None
    if arm == "planted":
        planted_replayed = G.point_sum(base, planted, p, a) == target
        if not planted_replayed or tuple(planted) not in set(map(tuple, witnesses)):
            raise ValueError("planted replay")

    identity = list(range(n))
    capacity, witness, residual = bucket_vectors(
        n, by_exponent, point_exponents, witnesses, identity
    )
    native_rank = circulant_rank(residual)
    control_ranks = []
    for labeling in control_permutations:
        _, _, control_residual = bucket_vectors(
            n, by_exponent, point_exponents, witnesses, labeling
        )
        control_ranks.append(circulant_rank(control_residual))

    positive = [1 if n % 2 or c % 2 == 0 else -1 for c in range(n)]
    positive_rank = circulant_rank(positive)
    if positive_rank != 1:
        raise ValueError("positive control")
    total_capacity = sum(capacity)
    eligible = 0 < len(witnesses) < total_capacity
    controls_sorted = sorted(control_ranks)
    control_median = median(control_ranks)
    return {
        "panel": panel,
        "p": p,
        "a": a,
        "b": b,
        "n": n,
        "arm": arm,
        "target": list(target),
        "target_seed": target_seed,
        "planted_ids": planted,
        "planted_replayed": planted_replayed,
        "primitive_root": zeta,
        "base_points": len(base),
        "base_x": len(valid_x),
        "lifting_exponents": sorted(by_exponent),
        "point_multiplicities": [by_exponent[i] for i in sorted(by_exponent)],
        "capacity_total": total_capacity,
        "witness_count": len(witnesses),
        "witness_hash": canonical_witness_hash(witnesses),
        "capacity": capacity,
        "witness_buckets": witness,
        "residual": residual,
        "residual_mass": sum(residual),
        "eligible": eligible,
        "native_rank": native_rank,
        "native_rank_ratio": fraction_row(Fraction(native_rank, n - 1)),
        "control_ranks": control_ranks,
        "control_q10": controls_sorted[3],
        "control_median": fraction_row(control_median),
        "native_to_control_median": (
            fraction_row(Fraction(native_rank, 1) / control_median)
            if control_median else None
        ),
        "positive_rank": positive_rank,
    }


def decide(cells):
    eligible = [cell for cell in cells if cell["panel"] == "oos" and cell["eligible"]]
    compact_advantages = sum(cell["native_rank"] < cell["control_q10"] for cell in eligible)
    ratios = [Fraction(cell["native_rank"], cell["n"] - 1) for cell in eligible]
    control_ratios = [
        Fraction(cell["native_rank"] * cell["control_median"]["denominator"],
                 cell["control_median"]["numerator"])
        for cell in eligible if cell["control_median"]["numerator"]
    ]
    enough = len(eligible) >= 5
    compact = (
        enough
        and all(cell["native_rank"] <= cell["n"] // 2 for cell in eligible)
        and median(ratios) <= Fraction(1, 2)
        and compact_advantages * 5 >= 4 * len(eligible)
    )
    dense = (
        enough
        and len(control_ratios) == len(eligible)
        and all(Fraction(cell["native_rank"], cell["n"] - 1) >= Fraction(3, 4)
                for cell in eligible)
        and median(control_ratios) >= Fraction(19, 20)
        and compact_advantages * 5 <= len(eligible)
    )
    decision = (
        "CHARACTER_FOURIER_COMPACT_ADVANCE" if compact
        else "CHARACTER_FOURIER_DENSE_STOP" if dense
        else "CHARACTER_FOURIER_INCONCLUSIVE"
    )
    return decision, {
        "oos_eligible_cells": len(eligible),
        "oos_native_below_q10": compact_advantages,
        "median_oos_native_rank_ratio": fraction_row(median(ratios)) if ratios else None,
        "median_oos_native_to_control_median": (
            fraction_row(median(control_ratios)) if control_ratios else None
        ),
    }


def produce():
    cache = {}
    cells = []
    for panel, fixtures in (("legacy", LEGACY), ("oos", OOS)):
        for p, a, b, sizes in fixtures:
            for n in sizes:
                cache.setdefault(n, permutations(n))
                for arm in ("fresh", "planted"):
                    cells.append(solve_cell(panel, p, a, b, n, arm, cache[n]))
    decision, summary = decide(cells)
    return {
        "schema": SCHEMA,
        "protocol_id": PROTOCOL,
        "master_label": MASTER_LABEL,
        "master_seed_hex": MASTER_HEX,
        "control_count": CONTROL_COUNT,
        "permutation_hashes": {str(n): permutation_hash(rows) for n, rows in sorted(cache.items())},
        "cells": cells,
        "summary": summary,
        "decision": decision,
    }


def selftest():
    assert circulant_rank([1, 1, 1, 1, 1]) == 1
    assert circulant_rank([1, -1] * 5) == 1
    assert circulant_rank([1, 0, 0, 0, 0]) == 5
    assert len(permutations(5)) == CONTROL_COUNT
    assert all(not is_affine(row) for row in permutations(10))
    print("character Fourier selftest: pass")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--selftest", action="store_true")
    args = parser.parse_args()
    if args.selftest:
        selftest()
        return
    print(json.dumps(produce(), sort_keys=True, separators=(",", ":")))


if __name__ == "__main__":
    main()
