#!/usr/bin/env python3
"""Independent Python/BigInt replay of the complete Kummer/BSGS panel."""

from __future__ import annotations

import argparse
import copy
import hashlib
import json
from pathlib import Path
from typing import Any


P = 2_147_483_647
A = 847_514_846
B = 2_087_444_724
N = 2_147_446_831
G = (625_037_715, 2_100_627_251)
WEIGHTS = (1, 3, 5, 7, 11, 13, 17, 19)
PANEL_SEED = 0x7738_4234_4238_3231
TARGET_XOR = 0x5441_5247_4554_5338
TARGET_INDEX_MIX = 0xA076_1D64_78BD_642F
TARGET_SECRET_XOR = 0x7365_6372_6574_0001
Point = tuple[int, int] | None


def load(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def point(raw: dict[str, Any]) -> tuple[int, int]:
    return int(raw["x"]), int(raw["y"])


def on_curve(value: Point) -> bool:
    if value is None:
        return True
    x, y = value
    return 0 <= x < P and 0 <= y < P and (y * y - x * x * x - A * x - B) % P == 0


def neg(value: Point) -> Point:
    return None if value is None else (value[0], (-value[1]) % P)


def add(left: Point, right: Point) -> Point:
    if left is None:
        return right
    if right is None:
        return left
    x1, y1 = left
    x2, y2 = right
    if x1 == x2 and (y1 + y2) % P == 0:
        return None
    if left == right:
        if y1 == 0:
            return None
        slope = (3 * x1 * x1 + A) * pow(2 * y1, -1, P) % P
    else:
        slope = (y2 - y1) * pow((x2 - x1) % P, -1, P) % P
    x3 = (slope * slope - x1 - x2) % P
    y3 = (slope * (x1 - x3) - y1) % P
    result = (x3, y3)
    if not on_curve(result):
        raise AssertionError("independent group addition produced an off-curve point")
    return result


def mul(scalar: int, value: Point) -> Point:
    result: Point = None
    addend = value
    while scalar:
        if scalar & 1:
            result = add(result, addend)
        addend = add(addend, addend)
        scalar >>= 1
    return result


def canonical_base(size: int) -> list[tuple[int, int]]:
    result: list[tuple[int, int]] = []
    for x in range(P):
        rhs = (x * x * x + A * x + B) % P
        y = pow(rhs, (P + 1) // 4, P)
        if y != 0 and y * y % P == rhs:
            result.append((x, min(y, P - y)))
            if len(result) == size:
                return result
    raise AssertionError("failed to derive canonical factor base")


def replay_witness(base: list[tuple[int, int]], witness: dict[str, Any]) -> Point:
    indices = witness["indices"]
    signs = witness["signs"]
    if len(indices) != 8 or len(signs) != 8:
        raise AssertionError("witness does not contain eight choices")
    total: Point = None
    for slot, weight in enumerate(WEIGHTS):
        index = int(indices[slot])
        if not 0 <= index < len(base):
            raise AssertionError("witness index is outside the B31 factor base")
        weighted = mul(weight, base[index])
        total = add(total, neg(weighted) if signs[slot] else weighted)
    return total


def witness_row(witness: dict[str, Any], rhs: int) -> list[int]:
    row = [0] * 32
    for slot, weight in enumerate(WEIGHTS):
        index = int(witness["indices"][slot])
        coefficient = -weight if witness["signs"][slot] else weight
        row[index] = (row[index] + coefficient) % N
    row[31] = rhs % N
    return row


def rref(rows: list[list[int]]) -> tuple[int, list[int] | None]:
    matrix = [[value % N for value in row] for row in rows]
    rank = 0
    for column in range(31):
        pivot = next((index for index in range(rank, len(matrix)) if matrix[index][column]), None)
        if pivot is None:
            continue
        matrix[rank], matrix[pivot] = matrix[pivot], matrix[rank]
        inverse = pow(matrix[rank][column], N - 2, N)
        matrix[rank] = [value * inverse % N for value in matrix[rank]]
        for index, row in enumerate(matrix):
            if index == rank or row[column] == 0:
                continue
            factor = row[column]
            matrix[index] = [
                (left - factor * right) % N
                for left, right in zip(row, matrix[rank], strict=True)
            ]
        rank += 1
        if rank == 31:
            break
    for row in matrix:
        if all(value == 0 for value in row[:31]) and row[31] != 0:
            raise AssertionError("independent elimination found an inconsistent row")
    if rank != 31:
        return rank, None
    matrix.sort(key=lambda row: next(index for index, value in enumerate(row[:31]) if value))
    logs = [0] * 31
    for index, row in enumerate(matrix[:31]):
        expected = [0] * 31
        expected[index] = 1
        if row[:31] != expected:
            raise AssertionError("independent matrix is not reduced to the identity")
        logs[index] = row[31]
    return rank, logs


def splitmix64(state: int) -> tuple[int, int]:
    state = (state + 0x9E37_79B9_7F4A_7C15) & ((1 << 64) - 1)
    value = state
    value = ((value ^ (value >> 30)) * 0xBF58_476D_1CE4_E5B9) & ((1 << 64) - 1)
    value = ((value ^ (value >> 27)) * 0x94D0_49BB_1331_11EB) & ((1 << 64) - 1)
    return state, value ^ (value >> 31)


def nonzero_scalar(state: int) -> tuple[int, int]:
    threshold = (-N) % (1 << 64) % N
    while True:
        state, value = splitmix64(state)
        if value >= threshold and value % N:
            return state, value % N


def secret_for_target(index: int) -> int:
    state = (
        PANEL_SEED
        ^ TARGET_XOR
        ^ (index * TARGET_INDEX_MIX & ((1 << 64) - 1))
        ^ TARGET_SECRET_XOR
    )
    _, scalar = nonzero_scalar(state)
    return scalar


def normalize_candidate_timing(report: dict[str, Any]) -> dict[str, Any]:
    value = copy.deepcopy(report)
    value.pop("fixture_generation_elapsed_ns", None)
    value.pop("setup_phase_elapsed_ns", None)
    value.pop("total_elapsed_ns", None)
    value["setup"].pop("construction_elapsed_ns", None)
    for message in value["setup"]["messages"]:
        message.pop("elapsed_ns", None)
    value["relation_collection"].pop("elapsed_ns", None)
    for query in value["relation_collection"]["queries"]:
        query["oracle"].pop("elapsed_ns", None)
    for recovery in value["recoveries"]:
        for query in recovery["queries"]:
            query.pop("elapsed_ns", None)
    for prefix in value["prefixes"]:
        prefix.pop("online_elapsed_ns", None)
        prefix.pop("fully_charged_elapsed_ns", None)
    return value


def candidate_paths(root: Path) -> list[Path]:
    return [
        root / f"complete-candidate-{arm}-t1024" / "prime31-kummer-complete-candidate-topology-t1024.json"
        for arm in ("a", "b")
    ]


def bsgs_paths(root: Path) -> list[Path]:
    return [
        root / f"complete-bsgs-m{m}-t1024" / f"prime31-kummer-complete-bsgs-m{m}-t1024.json"
        for m in (32768, 262144, 1048576)
    ]


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path)
    arguments = parser.parse_args()

    study = Path(__file__).resolve().parent
    root = study / "results" / "kummer-tensor-git-only-20261129"
    candidate_files = candidate_paths(root)
    bsgs_files = bsgs_paths(root)
    evidence = {
        str(path.relative_to(study)): digest(path) for path in candidate_files + bsgs_files
    }
    candidates = [load(path) for path in candidate_files]
    bsgs_rows = [load(path) for path in bsgs_files]
    base = canonical_base(31)
    if mul(N, G) is not None or not on_curve(G):
        raise SystemExit("generator/order certificate failed")

    expected_secrets = [secret_for_target(index) for index in range(1024)]
    expected_points = [mul(secret, G) for secret in expected_secrets]
    if any(value is None for value in expected_points):
        raise SystemExit("nonzero target stream contains infinity")

    relations_replayed = 0
    factor_logs_replayed = 0
    candidate_targets_replayed = 0
    bsgs_targets_replayed = 0
    mutations_rejected = 0
    candidate_summaries: list[dict[str, Any]] = []

    for report in candidates:
        if report["schema"] != "prime31.kummer-complete-candidate/v1":
            raise SystemExit("unexpected complete candidate schema")
        setup = report["setup"]
        if (
            setup["left_entries"] != 7_362_538
            or setup["right_entries"] != 7_356_256
            or setup["topology_canonical"] != "(((0,1),(2,7)),((3,4),(5,6)))"
        ):
            raise SystemExit("candidate reusable support does not match held-out B31")
        collection = report["relation_collection"]
        if collection["rank"] != 31 or len(collection["accepted_rows"]) != 31:
            raise SystemExit("candidate did not export exactly 31 accepted full-rank rows")
        rows: list[list[int]] = []
        for accepted in collection["accepted_rows"]:
            scalar = int(accepted["known_target_scalar"])
            public_target = point(accepted["public_target"])
            if mul(scalar, G) != public_target:
                raise SystemExit("known relation target does not match its public scalar")
            if replay_witness(base, accepted["witness"]) != public_target:
                raise SystemExit("accepted relation witness failed independent replay")
            row = witness_row(accepted["witness"], scalar)
            if row != accepted["row"]:
                raise SystemExit("accepted relation row does not match witness coefficients")
            rows.append(row)
            relations_replayed += 1
        rank, logs = rref(rows)
        if rank != 31 or logs is None or logs != collection["factor_base_logs"]:
            raise SystemExit("independent factor-base elimination disagrees")
        for index, log in enumerate(logs):
            if mul(log, G) != base[index]:
                raise SystemExit("independently recovered factor log failed replay")
            factor_logs_replayed += 1
        deleted_rank, _ = rref(rows[:-1])
        if deleted_rank != 30:
            raise SystemExit("deleted-relation rank mutation was not rejected")
        mutations_rejected += 1
        corrupt_logs = list(logs)
        corrupt_logs[0] = (corrupt_logs[0] + 1) % N
        if mul(corrupt_logs[0], G) == base[0]:
            raise SystemExit("corrupted factor log survived replay")
        mutations_rejected += 1

        recoveries = report["recoveries"]
        if len(recoveries) != 1024 or report["verified_target_count"] != 1024:
            raise SystemExit("candidate target transcript is incomplete")
        for index, recovery in enumerate(recoveries):
            public_q = point(recovery["public_q"])
            secret = expected_secrets[index]
            if (
                recovery["target_index"] != index
                or recovery["test_secret"] != secret
                or public_q != expected_points[index]
            ):
                raise SystemExit("candidate does not use the frozen target stream")
            offset = int(recovery["offset"])
            translated = add(public_q, mul(offset, G))
            if replay_witness(base, recovery["witness"]) != translated:
                raise SystemExit("target-recovery witness failed translated replay")
            row = witness_row(recovery["witness"], 0)
            recovered = (sum(row[column] * logs[column] for column in range(31)) - offset) % N
            if (
                recovered != recovery["recovered_log"]
                or recovered != secret
                or mul(recovered, G) != public_q
            ):
                raise SystemExit("candidate target log failed independent recovery")
            if not recovery["queries"]:
                raise SystemExit("candidate recovery omitted query accounting")
            successful_query = recovery["queries"][-1]
            if (
                not successful_query["relation_present"]
                or successful_query["first_witness"] != recovery["witness"]
                or point(successful_query["target"]) != translated
            ):
                raise SystemExit("candidate successful query binding failed")
            if any(query["relation_present"] for query in recovery["queries"][:-1]):
                raise SystemExit("candidate charged a failed query that reports a witness")
            candidate_targets_replayed += 1
        changed = copy.deepcopy(recoveries[0]["witness"])
        changed["signs"][0] = not changed["signs"][0]
        if replay_witness(base, changed) == point(recoveries[0]["public_q"]):
            raise SystemExit("one-sign target mutation unexpectedly survived")
        mutations_rejected += 1
        candidate_summaries.append(
            {
                "rank": rank,
                "relations_replayed": len(rows),
                "factor_logs_replayed": len(logs),
                "targets_replayed": len(recoveries),
            }
        )

    if normalize_candidate_timing(candidates[0]) != normalize_candidate_timing(candidates[1]):
        raise SystemExit("candidate A/B differ outside timing fields")

    reference_solutions: list[int] | None = None
    bsgs_summaries: list[dict[str, Any]] = []
    for report in bsgs_rows:
        if report["schema"] != "prime31.kummer-complete-bsgs-control/v1":
            raise SystemExit("unexpected complete BSGS schema")
        solutions = report["solutions"]
        if len(solutions) != 1024 or report["verified_target_count"] != 1024:
            raise SystemExit("BSGS transcript is incomplete")
        logs: list[int] = []
        for index, solution in enumerate(solutions):
            public_q = point(solution["public_q"])
            recovered = int(solution["recovered_log"])
            if (
                solution["target_index"] != index
                or solution["test_secret"] != expected_secrets[index]
                or public_q != expected_points[index]
                or recovered != expected_secrets[index]
                or mul(recovered, G) != public_q
            ):
                raise SystemExit("BSGS answer failed independent replay")
            logs.append(recovered)
            bsgs_targets_replayed += 1
        if reference_solutions is None:
            reference_solutions = logs
        elif logs != reference_solutions:
            raise SystemExit("BSGS table sizes disagree on recovered logs")
        bsgs_summaries.append(
            {"m": report["m"], "targets_replayed": len(solutions)}
        )

    if [row["recovered_log"] for row in candidates[0]["recoveries"]] != reference_solutions:
        raise SystemExit("candidate and BSGS recovered logs disagree")

    output = {
        "schema": "prime31.kummer-complete-independent-replay/v1",
        "implementation": "standalone Python integer affine arithmetic and modular RREF",
        "imports_candidate_code": False,
        "generator_order_n": True,
        "canonical_factor_base_points": len(base),
        "candidate_rows": candidate_summaries,
        "bsgs_rows": bsgs_summaries,
        "accepted_relations_replayed": relations_replayed,
        "factor_logs_replayed": factor_logs_replayed,
        "candidate_targets_replayed": candidate_targets_replayed,
        "bsgs_targets_replayed": bsgs_targets_replayed,
        "mutations_rejected": mutations_rejected,
        "candidate_ab_nontiming_identical": True,
        "all_solver_answers_identical": True,
        "all_checks_pass": True,
        "evidence_sha256": dict(sorted(evidence.items())),
        "claim_boundary": "independent correctness replay; not a performance or lower-bound certificate",
        "pcc": "unverified",
    }
    rendered = json.dumps(output, indent=2) + "\n"
    if arguments.output:
        arguments.output.write_text(rendered, encoding="utf-8")
    else:
        print(rendered, end="")


if __name__ == "__main__":
    main()
