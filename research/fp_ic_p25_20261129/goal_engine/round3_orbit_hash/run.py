#!/usr/bin/env python3
"""Run the frozen orbit-label additive-defect panel."""

from __future__ import annotations

import hashlib
import json
import math
import platform
import subprocess
import sys
import time
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parent
MANIFEST_PATH = ROOT / "seed-manifest.json"
MANIFEST_HASH_PATH = ROOT / "seed-manifest.sha256"
MASK64 = (1 << 64) - 1


class SplitMix64:
    def __init__(self, seed: int):
        self.state = seed

    def next(self) -> int:
        self.state = (self.state + 0x9E3779B97F4A7C15) & MASK64
        value = self.state
        value = ((value ^ (value >> 30)) * 0xBF58476D1CE4E5B9) & MASK64
        value = ((value ^ (value >> 27)) * 0x94D049BB133111EB) & MASK64
        return value ^ (value >> 31)


def mix64_array(values: np.ndarray) -> np.ndarray:
    values = values.astype(np.uint64, copy=True)
    values ^= values >> np.uint64(30)
    values *= np.uint64(0xBF58476D1CE4E5B9)
    values ^= values >> np.uint64(27)
    values *= np.uint64(0x94D049BB133111EB)
    values ^= values >> np.uint64(31)
    return values


def add(left, right, p: int, b: int):
    if left is None:
        return right
    if right is None:
        return left
    x1, y1 = left
    x2, y2 = right
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        slope = 3 * x1 * x1 * pow(2 * y1, -1, p) % p
    else:
        slope = (y2 - y1) * pow(x2 - x1, -1, p) % p
    x3 = (slope * slope - x1 - x2) % p
    return x3, (slope * (x1 - x3) - y1) % p


def multiply(k: int, point, p: int, b: int):
    out = None
    addend = point
    while k:
        if k & 1:
            out = add(out, addend, p, b)
        addend = add(addend, addend, p, b)
        k >>= 1
    return out


def load_manifest() -> dict:
    raw = MANIFEST_PATH.read_bytes()
    expected = MANIFEST_HASH_PATH.read_text().split()[0]
    if hashlib.sha256(raw).hexdigest() != expected:
        raise ValueError("seed manifest checksum mismatch")
    manifest = json.loads(raw)
    source = "isogeny-labs/crypto/orbit-additive-hash/2026-11-30/v1"
    if hashlib.sha256(source.encode()).hexdigest() != manifest["master_sha256"]:
        raise ValueError("master seed mismatch")
    for domain, key in (("pair", "pair_seeds"), ("hash", "hash_seeds"), ("schedule", "schedule_seeds")):
        derived = [
            hashlib.sha256(f"{source}/{domain}/{index}".encode()).hexdigest()[:16]
            for index in range(len(manifest[key]))
        ]
        if derived != manifest[key]:
            raise ValueError(f"{domain} seed derivation mismatch")
    return manifest


def enumerate_subgroup(p: int, b: int, r: int, generator):
    xs = np.zeros(r, dtype=np.int64)
    ys = np.zeros(r, dtype=np.int64)
    point = None
    for scalar in range(1, r):
        point = add(point, generator, p, b)
        if point is None:
            raise AssertionError(f"early identity at scalar {scalar}")
        xs[scalar], ys[scalar] = point
    if add(point, generator, p, b) is not None:
        raise AssertionError("[r]G is not the identity")
    return xs, ys


def draw_pairs(seed: int, count: int, r: int):
    rng = SplitMix64(seed)
    scalars = np.empty(count, dtype=np.int64)
    partners = np.empty(count, dtype=np.int64)
    sums = np.empty(count, dtype=np.int64)
    accepted = 0
    rejected = 0
    while accepted < count:
        left = 1 + rng.next() % (r - 1)
        right = 1 + rng.next() % (r - 1)
        total = (left + right) % r
        if total == 0:
            rejected += 1
            continue
        scalars[accepted] = left
        partners[accepted] = right
        sums[accepted] = total
        accepted += 1
    return scalars, partners, sums, rejected


def verify_group_law(xs, ys, left, right, total, p: int):
    x1, y1 = xs[left], ys[left]
    x2, y2 = xs[right], ys[right]
    x3, y3 = xs[total], ys[total]
    same = x1 == x2

    distinct = ~same
    dx = (x2[distinct] - x1[distinct]) % p
    dy = (y2[distinct] - y1[distinct]) % p
    first = ((x3[distinct] + x1[distinct] + x2[distinct]) % p) * (dx * dx % p) % p
    second = dy * dy % p
    if not np.array_equal(first, second):
        raise AssertionError("distinct-x group-law x check failed")
    first = (y3[distinct] + y1[distinct]) % p * dx % p
    second = dy * ((x1[distinct] - x3[distinct]) % p) % p
    if not np.array_equal(first, second):
        raise AssertionError("distinct-x group-law y check failed")

    if np.any(same):
        x = x1[same]
        y = y1[same]
        numerator = 3 * (x * x % p) % p
        denominator = 2 * y % p
        first = ((x3[same] + 2 * x) % p) * (denominator * denominator % p) % p
        second = numerator * numerator % p
        if not np.array_equal(first, second):
            raise AssertionError("doubling x check failed")
        first = (y3[same] + y) % p * denominator % p
        second = numerator * ((x - x3[same]) % p) % p
        if not np.array_equal(first, second):
            raise AssertionError("doubling y check failed")


def cell_stats(counts: np.ndarray) -> dict:
    samples = int(counts.sum())
    modulus = len(counts)
    expected = samples / modulus
    chi2 = float(np.square(counts - expected).sum() / expected)
    z_score = (chi2 - (modulus - 1)) / math.sqrt(2 * (modulus - 1))
    probabilities = counts / samples
    ordered = np.sort(counts)[::-1]
    k_999 = int(np.searchsorted(np.cumsum(ordered), math.ceil(0.999 * samples)) + 1)
    return {
        "samples": samples,
        "chi2": chi2,
        "z": z_score,
        "largest_bin_mass": float(counts.max() / samples),
        "effective_support": float(1.0 / np.square(probabilities).sum()),
        "k_999": k_999,
    }


def labels_for_indices(xs, ys, orbit_x, orbit_u, left, right, total, p: int, random_seed: int):
    triples = {}

    def pick(values, indices=(left, right, total)):
        return tuple(values[index] for index in indices)

    triples["raw_x"] = pick(xs)
    triples["orbit_X"] = pick(orbit_x)
    triples["orbit_u"] = pick(orbit_u)
    for multiplier in (3, 12):
        triples[f"mult{multiplier}_X"] = pick(
            orbit_x,
            tuple((multiplier * index) % len(xs) for index in (left, right, total)),
        )
    random_values = mix64_array(orbit_x.astype(np.uint64) ^ np.uint64(random_seed)) % np.uint64(p)
    triples["random_X"] = pick(random_values.astype(np.int64))
    triples["dlog"] = (left, right, total)
    return triples


def main() -> int:
    if len(sys.argv) != 2:
        raise SystemExit("usage: run.py OUTPUT_DIRECTORY")
    output = Path(sys.argv[1])
    if output.exists() and any(output.iterdir()):
        raise FileExistsError(f"output directory is not empty: {output}")
    output.mkdir(parents=True, exist_ok=True)

    started = time.perf_counter()
    manifest = load_manifest()
    fixture = manifest["fixture"]
    p, b, r = fixture["p"], fixture["b"], fixture["r"]
    generator = tuple(fixture["G"])
    if (generator[1] * generator[1] - generator[0] ** 3 - b) % p:
        raise AssertionError("generator is off curve")
    if multiply(r, generator, p, b) is not None:
        raise AssertionError("generator order check failed")

    table_started = time.perf_counter()
    xs, ys = enumerate_subgroup(p, b, r, generator)
    table_wall = time.perf_counter() - table_started
    orbit_x = xs * xs % p * xs % p
    orbit_u = ys * ys % p
    if not np.array_equal((orbit_u[1:] - b) % p, orbit_x[1:]):
        raise AssertionError("X = u-b gate failed")
    if not np.all(orbit_u[1:] == (xs[1:] * xs[1:] % p * xs[1:] + b) % p):
        raise AssertionError("curve census gate failed")

    zeta = next(
        pow(candidate, (p - 1) // 3, p)
        for candidate in range(2, p)
        if pow(candidate, (p - 1) // 3, p) != 1
    )
    if pow(zeta, 3, p) != 1:
        raise AssertionError("cube-root gate failed")
    for power in range(3):
        image_x = pow(zeta, power, p) * xs[1:] % p
        if not np.array_equal(image_x * image_x % p * image_x % p, orbit_x[1:]):
            raise AssertionError("orbit X invariance failed")
        for sign in (1, p - 1):
            image_y = sign * ys[1:] % p
            if not np.array_equal(image_y * image_y % p, orbit_u[1:]):
                raise AssertionError("orbit u invariance failed")

    table_hash = hashlib.sha256(xs.tobytes() + ys.tobytes()).hexdigest()
    random_seed = int(manifest["schedule_seeds"][0], 16)
    hash_seeds = [int(seed, 16) for seed in manifest["hash_seeds"]]
    moduli = manifest["moduli"]
    raw_path = output / "raw.jsonl"
    rejected_total = 0
    rows = 0
    pair_stream_hashes = []

    with raw_path.open("w") as raw_file:
        for replicate, seed_hex in enumerate(manifest["pair_seeds"]):
            left, right, total, rejected = draw_pairs(
                int(seed_hex, 16), manifest["samples_per_pair_stream"], r
            )
            rejected_total += rejected
            pair_stream_hashes.append(
                hashlib.sha256(left.tobytes() + right.tobytes() + total.tobytes()).hexdigest()
            )
            verify_group_law(xs, ys, left, right, total, p)
            for multiplier in manifest["multiplier_controls"]:
                verify_group_law(
                    xs,
                    ys,
                    multiplier * left % r,
                    multiplier * right % r,
                    multiplier * total % r,
                    p,
                )
            triples = labels_for_indices(
                xs, ys, orbit_x, orbit_u, left, right, total, p, random_seed
            )
            for arm, values in triples.items():
                field = r if arm == "dlog" else p
                for hash_index, seed in enumerate(hash_seeds):
                    multiplier = 1 + seed % (field - 1)
                    hashed = tuple((value * multiplier) % field for value in values)
                    for modulus in moduli:
                        buckets = tuple(modulus * value // field for value in hashed)
                        defects = (buckets[2] - buckets[0] - buckets[1]) % modulus
                        counts = np.bincount(defects, minlength=modulus)
                        record = {
                            "arm": arm,
                            "replicate": replicate,
                            "panel": "development" if replicate < 4 else "confirmation",
                            "pair_seed": seed_hex,
                            "hash_index": hash_index,
                            "hash_seed": manifest["hash_seeds"][hash_index],
                            "hash_multiplier": multiplier,
                            "modulus": modulus,
                            "counts": counts.tolist(),
                        }
                        record.update(cell_stats(counts))
                        raw_file.write(json.dumps(record, sort_keys=True) + "\n")
                        rows += 1

    raw_hash = hashlib.sha256(raw_path.read_bytes()).hexdigest()
    samples = manifest["samples_per_pair_stream"] * len(manifest["pair_seeds"])
    arms = 7
    cells_per_pair = arms * len(hash_seeds) * len(moduli)
    source_files = ("run.py", "check.py", "PROTOCOL.md", "seed-manifest.json")
    source_hashes = {
        name: hashlib.sha256((ROOT / name).read_bytes()).hexdigest() for name in source_files
    }
    source_commit = subprocess.run(
        ["git", "rev-parse", "HEAD"], cwd=ROOT, check=True, capture_output=True, text=True
    ).stdout.strip()
    meta = {
        "schema": "isogeny-labs/orbit-additive-hash-result/v1",
        "source_commit": source_commit,
        "source_sha256": source_hashes,
        "fixture": fixture,
        "zeta": zeta,
        "structural_gates": {
            "generator_on_curve": True,
            "generator_order": True,
            "complete_curve_census": True,
            "quotient_identity": True,
            "six_automorphism_invariance": True,
            "all_sampled_group_laws": True,
            "multiplier_homomorphisms": True,
        },
        "table": {
            "points": r - 1,
            "group_additions": r,
            "sha256_xy_i64_le": table_hash,
            "wall_seconds": table_wall,
        },
        "streams": {
            "accepted_pairs": samples,
            "rejected_identity_pairs": rejected_total,
            "pair_stream_sha256": pair_stream_hashes,
        },
        "accounting": {
            "raw_rows": rows,
            "cells_per_pair_stream": cells_per_pair,
            "coordinate_label_lookups": 3 * samples * arms,
            "hash_evaluations": 3 * samples * cells_per_pair,
            "defect_updates": samples * cells_per_pair,
            "mult3_control_group_operations": 6 * samples,
            "mult12_control_group_operations": 12 * samples,
            "timing_scope": "whole process, shared executor, diagnostic",
        },
        "environment": {
            "python": sys.version,
            "numpy": np.__version__,
            "platform": platform.platform(),
            "machine": platform.machine(),
        },
        "command": [sys.executable, *sys.argv],
        "manifest_sha256": hashlib.sha256(MANIFEST_PATH.read_bytes()).hexdigest(),
        "raw_sha256": raw_hash,
        "wall_seconds": time.perf_counter() - started,
        "exit_status": 0,
    }
    (output / "meta.json").write_text(json.dumps(meta, indent=2, sort_keys=True) + "\n")
    (output / "SHA256SUMS").write_text(
        f"{raw_hash}  raw.jsonl\n"
        f"{hashlib.sha256((output / 'meta.json').read_bytes()).hexdigest()}  meta.json\n"
    )
    print(json.dumps({"raw_rows": rows, "raw_sha256": raw_hash, "wall_seconds": meta["wall_seconds"]}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
