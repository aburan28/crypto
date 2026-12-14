#!/usr/bin/env python3
"""Retrospective protocol-completeness audit for frozen H122 output.

This does not modify, qualify, or replace the producer result.  It applies
the protocol's already-frozen pair-flip seeds and statistic to arms whose
retained rows satisfy b(-Q) = 1-b(Q), and reconstructs the frozen placebo.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import lzma
from pathlib import Path


PANEL_ORDERS = (47, 59, 67, 79)
ARMS = ("primary", "seeded", "second", "scaled")


def score(rows: list[dict[str, int]]) -> tuple[int, int]:
    matches0 = sum(row["bit"] == row["d"] % 2 for row in rows)
    matches1 = len(rows) - matches0
    return (matches0, 0) if matches0 >= matches1 else (matches1, 1)


def open_text(path: Path):
    if path.exists():
        return path.open(newline="", encoding="utf-8")
    compressed = path.with_name(path.name + ".xz")
    if compressed.exists():
        return lzma.open(compressed, mode="rt", newline="", encoding="utf-8")
    raise FileNotFoundError(path)


def exact_bytes(path: Path) -> bytes:
    if path.exists():
        return path.read_bytes()
    compressed = path.with_name(path.name + ".xz")
    if compressed.exists():
        with lzma.open(compressed, mode="rb") as handle:
            return handle.read()
    raise FileNotFoundError(path)


def read_rows(path: Path) -> dict[str, list[dict[str, int]]]:
    by_arm: dict[str, list[dict[str, int]]] = {arm: [] for arm in ARMS}
    with open_text(path) as handle:
        for raw in csv.DictReader(handle, delimiter="\t"):
            arm = raw["arm"]
            if arm not in by_arm:
                raise ValueError(f"unexpected arm {arm!r}")
            by_arm[arm].append(
                {key: int(raw[key]) for key in ("curve", "d", "bit")}
            )
    for arm, rows in by_arm.items():
        if len(rows) != 248:
            raise ValueError(f"{arm}: expected 248 rows, got {len(rows)}")
    return by_arm


def read_seeds(path: Path) -> tuple[dict[int, bytes], list[bytes]]:
    placebo: dict[int, bytes] = {}
    nulls: list[bytes] = []
    with open_text(path) as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            seed = bytes.fromhex(row["seed"])
            if len(seed) != 32:
                raise ValueError("seed length")
            if row["kind"] == "placebo":
                placebo[int(row["curve"])] = seed
            elif row["kind"] == "null":
                if int(row["index"]) != len(nulls):
                    raise ValueError("null seed order")
                nulls.append(seed)
            else:
                raise ValueError(f"unexpected seed kind {row['kind']!r}")
    if sorted(placebo) != [0, 1, 2, 3] or len(nulls) != 4096:
        raise ValueError("seed census")
    return placebo, nulls


def pair_rows(rows: list[dict[str, int]]) -> list[dict[str, int]]:
    pairs: list[dict[str, int]] = []
    for curve, order in enumerate(PANEL_ORDERS):
        by_d = {row["d"]: row for row in rows if row["curve"] == curve}
        if sorted(by_d) != list(range(1, order)):
            raise ValueError(f"curve {curve}: scalar census")
        for d in range(1, (order + 1) // 2):
            left, right = by_d[d], by_d[order - d]
            if left["bit"] + right["bit"] != 1:
                raise ValueError(f"curve {curve}, d={d}: noncomplement pair")
            pairs.append(left)
    if len(pairs) != 124:
        raise ValueError("pair census")
    return pairs


def reconstruct_placebo(
    primary: list[dict[str, int]], placebo_seeds: dict[int, bytes]
) -> list[dict[str, int]]:
    output = [dict(row) for row in primary]
    for curve, order in enumerate(PANEL_ORDERS):
        members = [row for row in output if row["curve"] == curve]
        by_d = {row["d"]: row for row in members}
        pair_count = (order - 1) // 2
        original = [by_d[d]["bit"] for d in range(1, pair_count + 1)]
        offset = 1 + int.from_bytes(placebo_seeds[curve][:8], "big") % (
            pair_count - 1
        )
        for index, d in enumerate(range(1, pair_count + 1)):
            bit = original[(index + offset) % pair_count]
            by_d[d]["bit"] = bit
            by_d[order - d]["bit"] = 1 - bit
    return output


def calibration(rows: list[dict[str, int]], nulls: list[bytes]) -> dict[str, int]:
    observed, polarity = score(rows)
    pairs = pair_rows(rows)
    exceedances = 0
    for seed in nulls:
        matches0 = 0
        for index, row in enumerate(pairs):
            randomized = row["bit"] ^ ((seed[index // 8] >> (index % 8)) & 1)
            if randomized == row["d"] % 2:
                matches0 += 2
        statistic = max(matches0, len(rows) - matches0)
        exceedances += statistic >= observed
    return {
        "matches": observed,
        "polarity": polarity,
        "null_exceedances": exceedances,
        "empirical_p_num": exceedances + 1,
        "empirical_p_den": len(nulls) + 1,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("evidence", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()

    run = args.evidence / "run-1"
    if not run.is_dir():
        run = args.evidence
    rows = read_rows(run / "ledger.tsv")
    placebo_seeds, nulls = read_seeds(run / "seed-streams.tsv")
    result = json.loads((run / "result.json").read_text(encoding="utf-8"))

    audited = {arm: calibration(rows[arm], nulls) for arm in ARMS}
    placebo_rows = reconstruct_placebo(rows["primary"], placebo_seeds)
    audited["pair_rotation_placebo"] = calibration(placebo_rows, nulls)
    planted = [dict(row, bit=row["d"] % 2) for row in rows["primary"]]
    audited["planted"] = calibration(planted, nulls)

    expected = {
        "primary": "primary_matches",
        "seeded": "seeded_matches",
        "second": "second_matches",
        "scaled": "scaled_matches",
        "pair_rotation_placebo": "placebo_matches",
        "planted": "planted_matches",
    }
    for arm, field in expected.items():
        if audited[arm]["matches"] != result[field]:
            raise ValueError(f"{arm}: frozen result score mismatch")
    if audited["primary"]["null_exceedances"] != result["null_exceedances"]:
        raise ValueError("primary null mismatch")

    output = {
        "schema": "isogeny-labs/h122-cubic-frobenius-simplex-frozen-audit/v1",
        "qualified_run_id": 49090073943,
        "qualified_result_sha256": hashlib.sha256(
            exact_bytes(run / "result.json")
        ).hexdigest(),
        "qualified_ledger_sha256": hashlib.sha256(
            exact_bytes(run / "ledger.tsv")
        ).hexdigest(),
        "qualified_seed_streams_sha256": hashlib.sha256(
            exact_bytes(run / "seed-streams.tsv")
        ).hexdigest(),
        "status": "RETROSPECTIVE_NONQUALIFIED_PROTOCOL_COMPLETENESS_AUDIT",
        "replacement_fitted": False,
        "frozen_statistic_reused": True,
        "frozen_null_seeds_reused": True,
        "arms": audited,
        "rational_zero": {
            "matches": result["rational_matches"],
            "calibration": "NOT_APPLICABLE_TO_COMPLEMENT_PAIR_FLIP_NULL",
            "reason": "constant-zero bits do not satisfy b(-Q)=1-b(Q)",
        },
        "protocol_deviations": [
            "qualified producer retained pair-flip calibration only for primary",
            "qualified verifier did not independently bind every reported control score",
            "qualified verifier did not reconstruct pair-rotation or rational controls",
        ],
    }
    args.output.write_text(
        json.dumps(output, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )


if __name__ == "__main__":
    main()
