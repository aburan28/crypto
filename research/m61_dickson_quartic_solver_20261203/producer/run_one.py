#!/usr/bin/env python3
"""Run one frozen public toy case with a hard wall and address-space cap.

This never starts by itself. The parent schedule decides whether B16 uses
the preregistered expansion-only path or has passed its B8 verifier gate.
"""

import argparse
import hashlib
import json
import resource
import subprocess
import sys
import time
from pathlib import Path

MANIFEST = {
    "p367_b4_pos": (367, 4, 26, 350, 120),
    "p367_b4_miss": (367, 4, 4, 183, 120),
    "p8191_b4_miss": (8191, 4, 0, 2791, 120),
    "p8191_b8_pos": (8191, 8, 6414, 4782, 120),
    "p8191_b8_miss": (8191, 8, 0, 2791, 120),
    "p8191_b8_legacy": (8191, 8, 5653, 7768, 120),
    "p8191_b16_pos": (8191, 16, 8109, 7732, 180),
    "p8191_b16_miss": (8191, 16, 1, 1857, 180),
    "p131071_b4_miss": (131071, 4, 0, 49533, 120),
    "p131071_b8_pos": (131071, 8, 108224, 47405, 120),
    "p131071_b8_miss": (131071, 8, 0, 49533, 120),
    "p131071_b16_pos": (131071, 16, 127649, 31352, 180),
    "p131071_b16_miss": (131071, 16, 0, 49533, 180),
}
AS_LIMIT = 2 * 1024 * 1024 * 1024


def address_cap():
    resource.setrlimit(resource.RLIMIT_AS, (AS_LIMIT, AS_LIMIT))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("binary", type=Path)
    parser.add_argument("fixture_id", choices=sorted(MANIFEST))
    parser.add_argument("output_dir", type=Path)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--expansion-only", action="store_true")
    mode.add_argument("--b16-solver-after-verified-gate", action="store_true")
    args = parser.parse_args()

    p, degree, x, y, budget = MANIFEST[args.fixture_id]
    if degree == 16 and not (args.expansion_only or args.b16_solver_after_verified_gate):
        parser.error("B16 requires explicit expansion-only or verified-gate mode")
    if degree != 16 and (args.expansion_only or args.b16_solver_after_verified_gate):
        parser.error("B16 mode flag on a B4/B8 fixture")
    binary = args.binary.resolve(strict=True)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    prefix = args.output_dir / args.fixture_id
    command = [str(binary), "--fixture", args.fixture_id, str(p), str(degree),
               str(x), str(y), str(budget), "32", str(prefix)]
    if args.expansion_only:
        command.append("--expansion-only")
    child_before = resource.getrusage(resource.RUSAGE_CHILDREN)
    start = time.monotonic_ns()
    timed_out = False
    returncode = None
    try:
        completed = subprocess.run(command, stdout=subprocess.PIPE,
                                   stderr=subprocess.PIPE, timeout=budget,
                                   preexec_fn=address_cap, check=False)
        stdout, stderr, returncode = completed.stdout, completed.stderr, completed.returncode
    except subprocess.TimeoutExpired as exc:
        timed_out = True
        stdout = exc.stdout or b""
        stderr = exc.stderr or b""
    elapsed_ns = time.monotonic_ns() - start
    child_after = resource.getrusage(resource.RUSAGE_CHILDREN)
    prefix.with_suffix(".stdout").write_bytes(stdout)
    prefix.with_suffix(".stderr").write_bytes(stderr)
    receipt = {
        "schema": "m61-dickson-quartic-external-runner/v1",
        "fixture_id": args.fixture_id,
        "command": command,
        "binary_sha256": hashlib.sha256(binary.read_bytes()).hexdigest(),
        "runner_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "rlimit_as_bytes": AS_LIMIT,
        "deadline_seconds": budget,
        "wall_ns": elapsed_ns,
        "timed_out": timed_out,
        "returncode": returncode,
        "stdout_bytes": len(stdout),
        "stderr_bytes": len(stderr),
        "child_user_cpu_ns": round((child_after.ru_utime - child_before.ru_utime) * 1e9),
        "child_system_cpu_ns": round((child_after.ru_stime - child_before.ru_stime) * 1e9),
        "child_peak_rss_kib": child_after.ru_maxrss,
        "preregistered_expansion_only": args.expansion_only,
    }
    temporary = prefix.with_suffix(".runner.json.tmp")
    temporary.write_text(json.dumps(receipt, sort_keys=True) + "\n")
    temporary.replace(prefix.with_suffix(".runner.json"))
    print(json.dumps(receipt, sort_keys=True))
    return 0 if returncode == 0 and not timed_out else 1


if __name__ == "__main__":
    sys.exit(main())
