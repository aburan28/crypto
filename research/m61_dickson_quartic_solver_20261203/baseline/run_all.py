#!/usr/bin/env python3
"""Run the frozen 13-case exact 2+2 baseline with external resource receipts.

Usage: python3 run_all.py BASELINE_BINARY NEW_OUTPUT_DIR
The supplied binary must be the separately compiled baseline.rs. This wrapper
does not compile code and never starts itself.
"""

import argparse
import hashlib
import json
import os
import resource
import signal
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path


FIXTURES = (
    ("p367_b4_pos", 120),
    ("p367_b4_miss", 120),
    ("p8191_b4_miss", 120),
    ("p8191_b8_pos", 120),
    ("p8191_b8_miss", 120),
    ("p8191_b8_legacy", 120),
    ("p8191_b16_pos", 180),
    ("p8191_b16_miss", 180),
    ("p131071_b4_miss", 120),
    ("p131071_b8_pos", 120),
    ("p131071_b8_miss", 120),
    ("p131071_b16_pos", 180),
    ("p131071_b16_miss", 180),
)
AS_LIMIT_BYTES = 2 * 1024 * 1024 * 1024


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat()


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_json(path: Path, value: dict) -> None:
    temporary = path.with_name(path.name + ".tmp")
    temporary.write_text(json.dumps(value, indent=2, sort_keys=True) + "\n")
    temporary.replace(path)


def address_cap() -> None:
    resource.setrlimit(resource.RLIMIT_AS, (AS_LIMIT_BYTES, AS_LIMIT_BYTES))


def rusage_dict(usage: resource.struct_rusage | None) -> dict | None:
    if usage is None:
        return None
    return {
        "user_cpu_ns": round(usage.ru_utime * 1_000_000_000),
        "system_cpu_ns": round(usage.ru_stime * 1_000_000_000),
        "max_rss_kib": usage.ru_maxrss,
        "minor_faults": usage.ru_minflt,
        "major_faults": usage.ru_majflt,
        "block_inputs": usage.ru_inblock,
        "block_outputs": usage.ru_oublock,
        "voluntary_context_switches": usage.ru_nvcsw,
        "involuntary_context_switches": usage.ru_nivcsw,
    }


def launch(command: list[str], stdout_path: Path, stderr_path: Path, wall_seconds: int) -> dict:
    """Use wait4 so RSS and CPU belong to this child, not earlier cases."""
    start = time.monotonic_ns()
    timed_out = False
    error = None
    returncode = None
    usage = None
    with stdout_path.open("wb") as stdout, stderr_path.open("wb") as stderr:
        try:
            process = subprocess.Popen(
                command,
                stdout=stdout,
                stderr=stderr,
                start_new_session=True,
                preexec_fn=address_cap,
            )
            deadline = time.monotonic() + wall_seconds
            while True:
                pid, status, usage = os.wait4(process.pid, os.WNOHANG)
                if pid == process.pid:
                    returncode = os.waitstatus_to_exitcode(status)
                    process.returncode = returncode
                    break
                remaining = deadline - time.monotonic()
                if remaining <= 0:
                    timed_out = True
                    try:
                        os.killpg(process.pid, signal.SIGKILL)
                    except ProcessLookupError:
                        pass
                    _, status, usage = os.wait4(process.pid, 0)
                    returncode = os.waitstatus_to_exitcode(status)
                    process.returncode = returncode
                    break
                time.sleep(min(0.025, remaining))
        except (OSError, subprocess.SubprocessError) as exc:
            error = f"{type(exc).__name__}: {exc}"
    return {
        "command": command,
        "wall_limit_seconds": wall_seconds,
        "wall_ns": time.monotonic_ns() - start,
        "timed_out": timed_out,
        "returncode": returncode,
        "launch_error": error,
        "child_rusage": rusage_dict(usage),
        "stdout_path": str(stdout_path),
        "stderr_path": str(stderr_path),
        "stdout_bytes": stdout_path.stat().st_size,
        "stderr_bytes": stderr_path.stat().st_size,
    }


def output_check(json_path: Path, tsv_path: Path, fixture_id: str) -> dict:
    """Check identity/shape while preserving the binary's original files."""
    result = {
        "json_path": str(json_path),
        "tsv_path": str(tsv_path),
        "json_sha256": digest(json_path) if json_path.is_file() else None,
        "tsv_sha256": digest(tsv_path) if tsv_path.is_file() else None,
        "json_bytes": json_path.stat().st_size if json_path.is_file() else None,
        "tsv_bytes": tsv_path.stat().st_size if tsv_path.is_file() else None,
        "valid": False,
        "error": None,
    }
    try:
        record = json.loads(json_path.read_text())
        fields = tsv_path.read_text().splitlines()[0].split("\t")
        if not isinstance(record, dict) or record.get("schema") != "m61-dickson-quartic-2plus2/v1":
            raise ValueError("wrong baseline JSON schema")
        if record.get("fixture_id") != fixture_id:
            raise ValueError("wrong baseline JSON fixture ID")
        if len(fields) != 8 or fields[0:2] != ["case", fixture_id]:
            raise ValueError("wrong baseline TSV case row")
        if fields[6] not in {"geometric_refusal", "miss", "witnesses"}:
            raise ValueError("wrong baseline TSV verdict")
        if not fields[7].isdigit() or int(fields[7]) != record.get("distinct_witnesses"):
            raise ValueError("baseline witness count mismatch")
        result["valid"] = True
    except (OSError, UnicodeError, IndexError, json.JSONDecodeError, ValueError) as exc:
        result["error"] = f"{type(exc).__name__}: {exc}"
    return result


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline_binary", type=Path)
    parser.add_argument("output_dir", type=Path)
    args = parser.parse_args()
    binary = args.baseline_binary.resolve(strict=True)
    if not binary.is_file() or not os.access(binary, os.X_OK):
        parser.error("baseline binary is not executable")
    out_dir = args.output_dir.resolve()
    if out_dir.exists() and any(out_dir.iterdir()):
        parser.error("output directory must be new or empty to preserve raw evidence")
    out_dir.mkdir(parents=True, exist_ok=True)
    binary_sha256 = digest(binary)
    runner_sha256 = digest(Path(__file__))
    summary_path = out_dir / "baseline_summary.json"
    summary = {
        "schema": "m61-dickson-quartic-2plus2-runner/v1",
        "started_utc": utc_now(),
        "complete": False,
        "binary": str(binary),
        "binary_sha256": binary_sha256,
        "runner_sha256": runner_sha256,
        "rlimit_as_bytes": AS_LIMIT_BYTES,
        "fixture_order": [id_ for id_, _ in FIXTURES],
        "cases": [],
    }
    write_json(summary_path, summary)
    for fixture_id, wall_seconds in FIXTURES:
        prefix = out_dir / fixture_id
        command = [str(binary), "--fixture", fixture_id, str(prefix)]
        execution = launch(
            command,
            Path(str(prefix) + ".stdout"),
            Path(str(prefix) + ".stderr"),
            wall_seconds,
        )
        output = output_check(prefix.with_suffix(".json"), prefix.with_suffix(".tsv"), fixture_id)
        receipt = {
            "schema": "m61-dickson-quartic-2plus2-case/v1",
            "fixture_id": fixture_id,
            "binary_sha256": binary_sha256,
            "runner_sha256": runner_sha256,
            "rlimit_as_bytes": AS_LIMIT_BYTES,
            "execution": execution,
            "output": output,
            "accepted": execution["returncode"] == 0 and not execution["timed_out"] and output["valid"],
        }
        receipt_path = Path(str(prefix) + ".runner.json")
        write_json(receipt_path, receipt)
        summary["cases"].append({
            "fixture_id": fixture_id,
            "receipt_path": str(receipt_path),
            "accepted": receipt["accepted"],
        })
        write_json(summary_path, summary)
    summary["complete"] = True
    summary["finished_utc"] = utc_now()
    summary["accepted"] = all(case["accepted"] for case in summary["cases"])
    write_json(summary_path, summary)
    print(json.dumps({
        "summary_path": str(summary_path),
        "accepted": summary["accepted"],
        "cases": len(summary["cases"]),
    }, sort_keys=True))
    return 0 if summary["accepted"] else 1


if __name__ == "__main__":
    sys.exit(main())
