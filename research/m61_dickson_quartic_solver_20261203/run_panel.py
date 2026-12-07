#!/usr/bin/env python3
"""Run the frozen 13-case Dickson quartic panel, including the B8 gates.

This is an orchestrator, not a solver. Each case goes through the frozen
producer/run_one.py wrapper, which imposes the solver wall and address-space
limits. Raw producer output and all external call receipts are retained.
"""

import argparse
import hashlib
import json
import os
import signal
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

from producer.run_one import MANIFEST


ORDER = (
    "p367_b4_pos",
    "p367_b4_miss",
    "p8191_b4_miss",
    "p8191_b8_pos",
    "p8191_b8_miss",
    "p8191_b8_legacy",
    "p8191_b16_pos",
    "p8191_b16_miss",
    "p131071_b4_miss",
    "p131071_b8_pos",
    "p131071_b8_miss",
    "p131071_b16_pos",
    "p131071_b16_miss",
)
RUNNER_GRACE_SECONDS = 30
PARTIAL_VERIFIER_SECONDS = 300
FULL_VERIFIER_SECONDS = 600


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat()


def write_json(path: Path, value: dict) -> None:
    temporary = path.with_name(path.name + ".tmp")
    temporary.write_text(json.dumps(value, indent=2, sort_keys=True) + "\n")
    temporary.replace(path)


def external_call(command: list[str], prefix: Path, timeout: int) -> dict:
    """Capture raw output and kill the entire process group on outer timeout."""
    start = time.monotonic_ns()
    timed_out = False
    error = None
    returncode = None
    stdout = b""
    stderr = b""
    try:
        process = subprocess.Popen(
            command, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
            start_new_session=True,
        )
        try:
            stdout, stderr = process.communicate(timeout=timeout)
        except subprocess.TimeoutExpired:
            timed_out = True
            try:
                os.killpg(process.pid, signal.SIGKILL)
            except ProcessLookupError:
                pass
            stdout, stderr = process.communicate()
        returncode = process.returncode
    except OSError as exc:
        error = f"{type(exc).__name__}: {exc}"
        stderr = error.encode()
    elapsed_ns = time.monotonic_ns() - start
    stdout_path = Path(str(prefix) + ".stdout")
    stderr_path = Path(str(prefix) + ".stderr")
    receipt_path = Path(str(prefix) + ".json")
    stdout_path.write_bytes(stdout)
    stderr_path.write_bytes(stderr)
    receipt = {
        "command": command,
        "wall_ns": elapsed_ns,
        "outer_deadline_seconds": timeout,
        "outer_timed_out": timed_out,
        "returncode": returncode,
        "error": error,
        "stdout_path": str(stdout_path),
        "stderr_path": str(stderr_path),
        "stdout_bytes": len(stdout),
        "stderr_bytes": len(stderr),
    }
    write_json(receipt_path, receipt)
    receipt["receipt_path"] = str(receipt_path)
    return receipt


def read_json(path: Path) -> tuple[dict | None, str | None]:
    if not path.exists():
        return None, "missing"
    try:
        value = json.loads(path.read_text())
    except (OSError, UnicodeError, json.JSONDecodeError) as exc:
        return None, f"invalid: {exc}"
    if not isinstance(value, dict):
        return None, "not an object"
    return value, None


def parse_case(path: Path, fixture_id: str) -> dict | None:
    """Read only enough TSV to decide the gate; the Rust verifier is final."""
    try:
        fields = path.read_text().splitlines()[0].split("\t")
    except (OSError, UnicodeError, IndexError):
        return None
    if len(fields) != 9 or fields[0] != "case" or fields[1] != fixture_id:
        return None
    p, degree, x, y, _ = MANIFEST[fixture_id]
    if fields[2:6] != [str(p), str(degree), str(x), str(y)]:
        return None
    if fields[6] not in {"solutions", "inconsistent", "undetermined"}:
        return None
    if fields[7] not in {"0", "1"} or not fields[8].isdigit():
        return None
    return {
        "verdict": fields[6],
        "timed_out": fields[7] == "1",
        "solution_count": int(fields[8]),
    }


def external_censor(
    output_dir: Path, fixture_id: str, reason: str, runner_receipt: dict | None,
) -> tuple[Path, dict]:
    """Preserve any producer TSV and give the truth verifier a censored row."""
    p, degree, x, y, _ = MANIFEST[fixture_id]
    timed_out = (
        runner_receipt["timed_out"]
        if runner_receipt is not None
        and isinstance(runner_receipt.get("timed_out"), bool)
        else True
    )
    censor_dir = output_dir / "external_censors"
    censor_dir.mkdir(exist_ok=True)
    path = censor_dir / f"{fixture_id}.tsv"
    path.write_text(
        f"case\t{fixture_id}\t{p}\t{degree}\t{x}\t{y}"
        f"\tundetermined\t{int(timed_out)}\t0\n"
    )
    return path, {
        "kind": "external_censor",
        "reason": reason,
        "synthetic_tsv_path": str(path),
        "synthetic_timed_out": timed_out,
    }


def run_case(
    producer: Path, runner: Path, fixture_id: str, output_dir: Path,
    log_dir: Path, expansion_only: bool, after_gate: bool,
) -> dict:
    _, degree, _, _, budget = MANIFEST[fixture_id]
    command = [
        sys.executable, str(runner), str(producer), fixture_id,
        str(output_dir),
    ]
    if degree == 16:
        command.append(
            "--expansion-only" if expansion_only
            else "--b16-solver-after-verified-gate"
        )
    if degree == 16 and expansion_only == after_gate:
        raise ValueError("B16 requires exactly one schedule decision")
    call = external_call(
        command, log_dir / f"{fixture_id}.runner_call",
        budget + RUNNER_GRACE_SECONDS,
    )
    producer_tsv = output_dir / f"{fixture_id}.tsv"
    producer_cost = output_dir / f"{fixture_id}.json"
    runner_path = output_dir / f"{fixture_id}.runner.json"
    runner_receipt, receipt_error = read_json(runner_path)
    producer_record, producer_record_error = read_json(producer_cost)
    parsed_producer_case = parse_case(producer_tsv, fixture_id)
    reason = None
    if call["outer_timed_out"]:
        reason = "panel_outer_runner_deadline"
    elif call["returncode"] != 0:
        reason = "runner_nonzero_exit"
    elif receipt_error is not None:
        reason = f"runner_receipt_{receipt_error}"
    elif runner_receipt.get("fixture_id") != fixture_id:
        reason = "runner_receipt_fixture_mismatch"
    elif runner_receipt.get("returncode") != 0 or runner_receipt.get("timed_out"):
        reason = "runner_receipt_reports_incomplete"
    elif runner_receipt.get("preregistered_expansion_only") is not expansion_only:
        reason = "runner_receipt_mode_mismatch"
    elif not producer_tsv.exists():
        reason = "producer_tsv_missing"
    elif not producer_cost.exists():
        reason = "producer_cost_json_missing"
    elif parsed_producer_case is None:
        reason = "producer_tsv_malformed_or_manifest_mismatch"
    elif producer_record_error is not None:
        reason = f"producer_cost_json_{producer_record_error}"
    elif (
        producer_record.get("fixture_id") != fixture_id
        or producer_record.get("verdict") != parsed_producer_case["verdict"]
        or producer_record.get("timed_out") is not parsed_producer_case["timed_out"]
        or producer_record.get("solution_count") != parsed_producer_case["solution_count"]
        or producer_record.get("preregistered_censor") is not expansion_only
    ):
        reason = "producer_cost_case_mismatch"

    if reason is None:
        selected_tsv = producer_tsv
        censor = None
        external_status = "completed"
    else:
        selected_tsv, censor = external_censor(
            output_dir, fixture_id, reason, runner_receipt,
        )
        external_status = "external_censor"

    return {
        "fixture_id": fixture_id,
        "mode": "expansion_only" if expansion_only else "solver_or_geometric",
        "b16_after_verified_gate": after_gate,
        "external_status": external_status,
        "runner_call": call,
        "runner_receipt_path": str(runner_path) if runner_path.exists() else None,
        "runner_receipt_error": receipt_error,
        "runner_receipt": runner_receipt,
        "producer_tsv_path": str(producer_tsv) if producer_tsv.exists() else None,
        "producer_cost_path": str(producer_cost) if producer_cost.exists() else None,
        "producer_cost_error": producer_record_error,
        "selected_tsv_path": str(selected_tsv),
        "selected_case": parse_case(selected_tsv, fixture_id),
        "censor": censor,
    }


def run_verifier(
    verifier: Path, paths: list[str], log_dir: Path,
    name: str, partial: bool,
) -> dict:
    command = [str(verifier)]
    if partial:
        command.append("--partial")
    command.extend(paths)
    call = external_call(
        command, log_dir / f"{name}.verifier_call",
        PARTIAL_VERIFIER_SECONDS if partial else FULL_VERIFIER_SECONDS,
    )
    return {
        "name": name,
        "partial": partial,
        "case_paths": paths,
        "verified": call["returncode"] == 0 and not call["outer_timed_out"],
        "call": call,
    }


def gate_for_prime(prime: int, cases: dict[str, dict], verification: dict) -> dict:
    pos = cases[f"p{prime}_b8_pos"]
    miss = cases[f"p{prime}_b8_miss"]
    pos_case = pos["selected_case"]
    miss_case = miss["selected_case"]
    complete = (
        pos["external_status"] == "completed"
        and miss["external_status"] == "completed"
        and pos_case is not None
        and miss_case is not None
        and pos_case["verdict"] == "solutions"
        and miss_case["verdict"] == "inconsistent"
        and not pos_case["timed_out"]
        and not miss_case["timed_out"]
    )
    allow = complete and verification["verified"]
    return {
        "prime": prime,
        "b8_pair_complete": complete,
        "partial_verifier_passed": verification["verified"],
        "allow_b16_solver": allow,
        "b16_mode": "solver" if allow else "expansion_only",
        "reason": "complete_verified_b8_pair" if allow
        else "same_prime_b8_pair_not_complete_verified",
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("producer_binary", type=Path)
    parser.add_argument("verifier_binary", type=Path)
    parser.add_argument("output_dir", type=Path)
    args = parser.parse_args()
    if tuple(MANIFEST) != ORDER:
        parser.error("run_one.py manifest order differs from frozen protocol")
    producer = args.producer_binary.resolve(strict=True)
    verifier = args.verifier_binary.resolve(strict=True)
    for path in (producer, verifier):
        if not path.is_file() or not os.access(path, os.X_OK):
            parser.error(f"binary is not executable: {path}")
    output_dir = args.output_dir.resolve()
    if output_dir.exists() and not output_dir.is_dir():
        parser.error("output path exists and is not a directory")
    if output_dir.exists() and any(output_dir.iterdir()):
        parser.error("output directory must be new or empty to preserve raw evidence")
    output_dir.mkdir(parents=True, exist_ok=True)
    log_dir = output_dir / "panel_logs"
    log_dir.mkdir()
    here = Path(__file__).resolve().parent
    runner = here / "producer" / "run_one.py"
    summary_path = output_dir / "panel_summary.json"
    summary = {
        "schema": "m61-dickson-quartic-panel/v1",
        "started_utc": utc_now(),
        "complete": False,
        "protocol_sha256": sha256(here / "PROTOCOL.md"),
        "panel_source_sha256": sha256(Path(__file__)),
        "runner_sha256": sha256(runner),
        "producer_binary": str(producer),
        "producer_binary_sha256": sha256(producer),
        "verifier_binary": str(verifier),
        "verifier_binary_sha256": sha256(verifier),
        "manifest_order": list(ORDER),
        "cases": [],
        "verifications": [],
        "gates": {},
    }
    write_json(summary_path, summary)
    by_id = {}
    for fixture_id in ORDER:
        if fixture_id == "p8191_b8_legacy":
            prime = 8191
            pair = [by_id[f"p{prime}_b8_{label}"]["selected_tsv_path"]
                    for label in ("pos", "miss")]
            verification = run_verifier(
                verifier, pair, log_dir, f"p{prime}_b8_pair", True,
            )
            summary["verifications"].append(verification)
            summary["gates"][str(prime)] = gate_for_prime(prime, by_id, verification)
            write_json(summary_path, summary)
        elif fixture_id == "p131071_b16_pos":
            prime = 131071
            pair = [by_id[f"p{prime}_b8_{label}"]["selected_tsv_path"]
                    for label in ("pos", "miss")]
            verification = run_verifier(
                verifier, pair, log_dir, f"p{prime}_b8_pair", True,
            )
            summary["verifications"].append(verification)
            summary["gates"][str(prime)] = gate_for_prime(prime, by_id, verification)
            write_json(summary_path, summary)

        degree = MANIFEST[fixture_id][1]
        prime = MANIFEST[fixture_id][0]
        after_gate = degree == 16 and summary["gates"][str(prime)]["allow_b16_solver"]
        expansion_only = degree == 16 and not after_gate
        case = run_case(
            producer, runner, fixture_id, output_dir, log_dir,
            expansion_only, after_gate,
        )
        by_id[fixture_id] = case
        summary["cases"].append(case)
        write_json(summary_path, summary)

    paths = [by_id[fixture_id]["selected_tsv_path"] for fixture_id in ORDER]
    full = run_verifier(verifier, paths, log_dir, "full_panel", False)
    summary["verifications"].append(full)
    censors = sum(
        case["selected_case"] is None
        or case["selected_case"]["verdict"] == "undetermined"
        for case in summary["cases"]
    )
    summary["external_censors"] = sum(
        case["external_status"] == "external_censor" for case in summary["cases"]
    )
    summary["censored_cases"] = censors
    summary["complete"] = True
    summary["finished_utc"] = utc_now()
    summary["status"] = (
        "verifier_failure" if not full["verified"]
        else "verified_with_censors" if censors
        else "verified_complete"
    )
    write_json(summary_path, summary)
    print(json.dumps({
        "summary_path": str(summary_path),
        "status": summary["status"],
        "censored_cases": censors,
        "external_censors": summary["external_censors"],
        "b16_gates": summary["gates"],
    }, sort_keys=True))
    return 0 if full["verified"] else 1


if __name__ == "__main__":
    sys.exit(main())
