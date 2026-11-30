#!/usr/bin/env python3
"""Independently check retained orbit-label additive-hash records."""

from __future__ import annotations

import hashlib
import json
import math
import statistics
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parent
MASK64 = (1 << 64) - 1
ARMS = ("raw_x", "orbit_X", "orbit_u", "mult3_X", "mult12_X", "random_X", "dlog")


def next_word(state: int):
    state = (state + 0x9E3779B97F4A7C15) & MASK64
    value = state
    value = ((value ^ (value >> 30)) * 0xBF58476D1CE4E5B9) & MASK64
    value = ((value ^ (value >> 27)) * 0x94D049BB133111EB) & MASK64
    return state, value ^ (value >> 31)


def add(left, right, p: int):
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


def multiply(scalar: int, point, p: int):
    out = None
    addend = point
    while scalar:
        if scalar & 1:
            out = add(out, addend, p)
        addend = add(addend, addend, p)
        scalar >>= 1
    return out


def stats(counts):
    samples = sum(counts)
    modulus = len(counts)
    expected = samples / modulus
    chi2 = sum((count - expected) ** 2 / expected for count in counts)
    z_score = (chi2 - (modulus - 1)) / math.sqrt(2 * (modulus - 1))
    probabilities = [count / samples for count in counts]
    ordered = sorted(counts, reverse=True)
    target = math.ceil(0.999 * samples)
    running = 0
    k_999 = 0
    for count in ordered:
        running += count
        k_999 += 1
        if running >= target:
            break
    return {
        "samples": samples,
        "chi2": chi2,
        "z": z_score,
        "largest_bin_mass": max(counts) / samples,
        "effective_support": 1 / sum(probability * probability for probability in probabilities),
        "k_999": k_999,
    }


def close(left: float, right: float) -> bool:
    return math.isclose(left, right, rel_tol=1e-12, abs_tol=1e-12)


def slope(rows) -> float:
    xs = [math.log(row["modulus"]) for row in rows]
    ys = [math.log(row["k_999"]) for row in rows]
    return statistics.linear_regression(xs, ys).slope


def point_count(fixture) -> int:
    p, b = fixture["p"], fixture["b"]
    values = np.arange(p, dtype=np.int64)
    squares = np.zeros(p, dtype=np.bool_)
    squares[values * values % p] = True
    rhs = values * values % p * values % p
    rhs = (rhs + b) % p
    return 1 + int(np.count_nonzero(rhs == 0)) + 2 * int(np.count_nonzero((rhs != 0) & squares[rhs]))


def check_manifest():
    path = ROOT / "seed-manifest.json"
    raw = path.read_bytes()
    expected = (ROOT / "seed-manifest.sha256").read_text().split()[0]
    assert hashlib.sha256(raw).hexdigest() == expected
    manifest = json.loads(raw)
    source = "isogeny-labs/crypto/orbit-additive-hash/2026-11-30/v1"
    assert hashlib.sha256(source.encode()).hexdigest() == manifest["master_sha256"]
    for domain, key in (("pair", "pair_seeds"), ("hash", "hash_seeds"), ("schedule", "schedule_seeds")):
        assert manifest[key] == [
            hashlib.sha256(f"{source}/{domain}/{index}".encode()).hexdigest()[:16]
            for index in range(len(manifest[key]))
        ]
    return manifest


def replay_pair_hash(seed_hex: str, count: int, order: int):
    state = int(seed_hex, 16)
    left = np.empty(count, dtype=np.int64)
    right = np.empty(count, dtype=np.int64)
    total = np.empty(count, dtype=np.int64)
    accepted = 0
    rejected = 0
    while accepted < count:
        state, first = next_word(state)
        state, second = next_word(state)
        first = 1 + first % (order - 1)
        second = 1 + second % (order - 1)
        summed = (first + second) % order
        if summed == 0:
            rejected += 1
            continue
        left[accepted] = first
        right[accepted] = second
        total[accepted] = summed
        accepted += 1
    digest = hashlib.sha256(left.tobytes() + right.tobytes() + total.tobytes()).hexdigest()
    return digest, rejected


def main() -> int:
    if len(sys.argv) != 2:
        raise SystemExit("usage: check.py RESULT_DIRECTORY")
    result = Path(sys.argv[1])
    manifest = check_manifest()
    meta = json.loads((result / "meta.json").read_text())
    raw_bytes = (result / "raw.jsonl").read_bytes()
    assert hashlib.sha256(raw_bytes).hexdigest() == meta["raw_sha256"]
    for line in (result / "SHA256SUMS").read_text().splitlines():
        digest, name = line.split()
        assert hashlib.sha256((result / name).read_bytes()).hexdigest() == digest

    for name, digest in meta["source_sha256"].items():
        assert hashlib.sha256((ROOT / name).read_bytes()).hexdigest() == digest
    current = subprocess.run(
        ["git", "rev-parse", "HEAD"], cwd=ROOT, check=True, capture_output=True, text=True
    ).stdout.strip()
    ancestor = subprocess.run(
        ["git", "merge-base", "--is-ancestor", meta["source_commit"], current], cwd=ROOT
    )
    assert ancestor.returncode == 0

    fixture = manifest["fixture"]
    assert point_count(fixture) == fixture["r"]
    generator = tuple(fixture["G"])
    assert (generator[1] ** 2 - generator[0] ** 3 - fixture["b"]) % fixture["p"] == 0
    assert multiply(fixture["r"], generator, fixture["p"]) is None

    replayed = [
        replay_pair_hash(seed, manifest["samples_per_pair_stream"], fixture["r"])
        for seed in manifest["pair_seeds"]
    ]
    assert [item[0] for item in replayed] == meta["streams"]["pair_stream_sha256"]
    assert sum(item[1] for item in replayed) == meta["streams"]["rejected_identity_pairs"]

    records = [json.loads(line) for line in raw_bytes.splitlines()]
    expected_rows = len(ARMS) * len(manifest["pair_seeds"]) * len(manifest["hash_seeds"]) * len(manifest["moduli"])
    assert len(records) == expected_rows == meta["accounting"]["raw_rows"]
    unique = set()
    by_cell = {}
    for record in records:
        key = (record["arm"], record["replicate"], record["hash_index"], record["modulus"])
        assert key not in unique
        unique.add(key)
        assert record["arm"] in ARMS
        assert record["panel"] == ("development" if record["replicate"] < 4 else "confirmation")
        assert len(record["counts"]) == record["modulus"]
        recomputed = stats(record["counts"])
        for name in ("samples", "k_999"):
            assert record[name] == recomputed[name]
        for name in ("chi2", "z", "largest_bin_mass", "effective_support"):
            assert close(record[name], recomputed[name])
        by_cell[key] = record

    slopes = defaultdict(list)
    ratios_1024 = defaultdict(list)
    replicate_ratios = defaultdict(lambda: defaultdict(list))
    for arm in ARMS:
        for replicate in range(len(manifest["pair_seeds"])):
            for hash_index in range(len(manifest["hash_seeds"])):
                series = [by_cell[arm, replicate, hash_index, modulus] for modulus in manifest["moduli"]]
                value = slope(series)
                panel = "development" if replicate < 4 else "confirmation"
                slopes[(arm, panel)].append(value)
                ratio = by_cell[arm, replicate, hash_index, 1024]["k_999"] / 1024
                ratios_1024[(arm, panel)].append(ratio)
                replicate_ratios[arm][replicate].append(ratio)

    summary = {}
    for arm in ARMS:
        summary[arm] = {}
        for panel in ("development", "confirmation"):
            summary[arm][panel] = {
                "median_slope": statistics.median(slopes[arm, panel]),
                "min_slope": min(slopes[arm, panel]),
                "max_slope": max(slopes[arm, panel]),
                "median_k999_ratio_m1024": statistics.median(ratios_1024[arm, panel]),
            }

    dlog_confirmation = summary["dlog"]["confirmation"]
    gate1 = (
        dlog_confirmation["median_slope"] <= 0.25
        and dlog_confirmation["median_k999_ratio_m1024"] <= 0.25
    )
    arm_gates = {}
    for arm in ("orbit_X", "orbit_u"):
        confirmation = summary[arm]["confirmation"]
        replicate_passes = sum(
            statistics.median(replicate_ratios[arm][replicate]) <= 0.5
            for replicate in range(4, 8)
        )
        gate2 = confirmation["median_slope"] <= 0.85 and replicate_passes >= 3
        quotient_k = confirmation["median_k999_ratio_m1024"]
        gate3 = all(
            confirmation["median_slope"] <= summary[control]["confirmation"]["median_slope"] - 0.10
            and quotient_k <= 0.75 * summary[control]["confirmation"]["median_k999_ratio_m1024"]
            for control in ("mult3_X", "mult12_X")
        )
        repeated_cells = []
        for modulus in manifest["moduli"]:
            for hash_index in range(len(manifest["hash_seeds"])):
                group = [by_cell[arm, replicate, hash_index, modulus] for replicate in range(4, 8)]
                pooled = [sum(record["counts"][index] for record in group) for index in range(modulus)]
                pooled_z = stats(pooled)["z"]
                if sum(record["z"] >= 6 for record in group) >= 3 and pooled_z >= 10:
                    repeated_cells.append({"modulus": modulus, "hash_index": hash_index, "pooled_z": pooled_z})
        gate4 = bool(repeated_cells)
        arm_gates[arm] = {
            "gate2_support": gate2,
            "gate3_multiplier_separation": gate3,
            "gate4_repeated_z": gate4,
            "replicate_support_passes": replicate_passes,
            "repeated_cells": repeated_cells,
            "candidate": gate2 and gate3 and gate4,
        }

    report = {
        "schema": "isogeny-labs/orbit-additive-hash-check/v1",
        "valid": gate1 and all(meta["structural_gates"].values()),
        "positive_control_gate": gate1,
        "candidate_arms": [arm for arm, gates in arm_gates.items() if gates["candidate"]],
        "arm_gates": arm_gates,
        "summary": summary,
        "rows_checked": len(records),
        "pair_streams_replayed": len(replayed),
        "full_curve_order": fixture["r"],
    }
    (result / "report.json").write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    lines = [
        f"valid {report['valid']}",
        f"positive_control_gate {gate1}",
        "candidate_arms " + (",".join(report["candidate_arms"]) or "none"),
    ]
    for arm in ARMS:
        for panel in ("development", "confirmation"):
            values = summary[arm][panel]
            lines.append(
                f"{arm} {panel} median_slope {values['median_slope']:.9f} "
                f"median_k999_ratio_m1024 {values['median_k999_ratio_m1024']:.9f}"
            )
    for arm, gates in arm_gates.items():
        lines.append(f"{arm} gates {json.dumps(gates, sort_keys=True)}")
    (result / "summary.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    return 0 if report["valid"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
