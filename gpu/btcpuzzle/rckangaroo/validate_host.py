#!/usr/bin/env python3
"""Differential and sanitizer checks, with optional exploratory host diagnostics."""

from __future__ import annotations

import argparse
import json
import os
import platform
import shlex
import statistics
import subprocess
import time
from pathlib import Path

from build import ROOT, materialize, sha256


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, type=Path, help="new evidence directory")
    parser.add_argument("--benchmark", action="store_true")
    args = parser.parse_args()
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=False)
    protocol = json.loads((ROOT / "PROTOCOL.json").read_text())
    receipt = {
        "status": "running",
        "platform": platform.platform(),
        "architecture": platform.machine(),
        "processor": platform.processor(),
        "logical_cpus": os.cpu_count(),
        "protocol": protocol,
        "protocol_sha256": sha256(ROOT / "PROTOCOL.json"),
        "test_sha256": sha256(ROOT / "test_host.cpp"),
        "validator_sha256": sha256(__file__),
        "runs": [],
    }
    cxx = shlex.split(os.environ.get("CXX", "c++"))
    binaries = {}

    def run(command, label, parse=False):
        began = time.monotonic()
        entry = {"label": label, "command": list(map(str, command))}
        receipt["runs"].append(entry)
        try:
            result = subprocess.run(command, capture_output=True, text=True, timeout=60)
            entry.update(returncode=result.returncode, stdout=result.stdout, stderr=result.stderr)
            if result.returncode:
                raise RuntimeError(f"{label}: exit {result.returncode}")
            if parse:
                entry["result"] = json.loads(result.stdout)
                if entry["result"]["status"] != "passed":
                    raise RuntimeError(f"{label}: correctness failure")
        except subprocess.TimeoutExpired as error:
            entry.update(status="timeout", stdout=str(error.stdout), stderr=str(error.stderr))
            raise RuntimeError(f"{label}: timeout") from error
        finally:
            entry["process_seconds"] = time.monotonic() - began
            (output / "receipt.json").write_text(json.dumps(receipt, indent=2) + "\n")
        return entry

    try:
        run([*cxx, "--version"], "compiler")
        for variant in ("reference", "optimized"):
            source = output / variant
            manifest = materialize(source, variant)
            receipt[variant + "_source_sha256"] = {p.name: sha256(p) for p in source.iterdir()}
            receipt["upstream_commit"] = manifest["commit"]
            binary = output / (variant + "-host")
            flags = ["-std=c++17", "-O2", "-Wno-unknown-pragmas", "-I", str(source)]
            run(
                cxx
                + flags
                + [str(ROOT / "test_host.cpp"), str(source / "utils.cpp"), "-o", str(binary)],
                variant + "-compile",
            )
            binaries[variant] = binary
            snapshot = output / (variant + ".dat")
            run([binary, "check", snapshot], variant + "-check", parse=True)
            receipt[variant + "_snapshot_sha256"] = sha256(snapshot)
            sanitized = output / (variant + "-sanitized")
            run(
                cxx
                + flags
                + [
                    "-O1",
                    "-g",
                    "-fsanitize=address,undefined",
                    "-fno-omit-frame-pointer",
                    str(ROOT / "test_host.cpp"),
                    str(source / "utils.cpp"),
                    "-o",
                    str(sanitized),
                ],
                variant + "-sanitize-compile",
            )
            run(
                [sanitized, "check", output / (variant + "-sanitized.dat")],
                variant + "-sanitize-check",
                parse=True,
            )
            if variant == "optimized":
                data = snapshot.read_bytes()
                for size in (0, 255, 257, 260, 270, len(data) - 1):
                    truncated = output / f"truncated-{size}.dat"
                    truncated.write_bytes(data[:size])
                    run([sanitized, "truncated", truncated], f"truncated-{size}", parse=True)
        if receipt["reference_snapshot_sha256"] != receipt["optimized_snapshot_sha256"]:
            raise RuntimeError("serialized reference and optimized databases differ")
        for variant, other in (("reference", "optimized"), ("optimized", "reference")):
            run(
                [binaries[variant], "load", output / (other + ".dat")],
                variant + "-cross-load",
                parse=True,
            )
        receipt["correctness"] = "passed"
        if args.benchmark:
            samples = {v: [] for v in binaries}
            for count in protocol["diagnostic_cases"]:
                for repetition in range(protocol["repetitions"]):
                    order = ["reference", "optimized"]
                    if repetition % 2:
                        order.reverse()
                    for variant in order:
                        entry = run(
                            [binaries[variant], "bench", str(count)],
                            f"diagnostic-{count}-{repetition}-{variant}",
                            parse=True,
                        )
                        entry.update(variant=variant, records=count, repetition=repetition)
                        samples[variant].append(entry)
            receipt["diagnostics"] = {
                str(count): {
                    variant: {
                        phase: statistics.median(
                            e["result"][phase] for e in entries if e["records"] == count
                        )
                        for phase in ("insert_seconds", "count_seconds", "clear_seconds")
                    }
                    for variant, entries in samples.items()
                }
                for count in protocol["diagnostic_cases"]
            }
            # Preserve raw timer readings, but never present a quantized zero
            # as a measured zero-cost component or use it as a ratio divisor.
            for variants in receipt["diagnostics"].values():
                for phases in variants.values():
                    if phases["count_seconds"] <= 0:
                        phases["count_seconds"] = None
                        phases["count_status"] = "below_timer_resolution"
        receipt["status"] = "passed"
        receipt["performance_tier"] = "exploratory host component diagnostics"
        receipt["end_to_end_speedup"] = None
    except (OSError, RuntimeError, ValueError, subprocess.CalledProcessError) as error:
        receipt.update(status="failed", error=str(error))
    # Path objects in command argv are normalized when recording each run.
    (output / "receipt.json").write_text(json.dumps(receipt, indent=2) + "\n")
    print(
        json.dumps(
            {
                k: receipt[k]
                for k in ("status", "correctness", "diagnostics", "error")
                if k in receipt
            },
            indent=2,
        )
    )
    return 0 if receipt["status"] == "passed" else 1


if __name__ == "__main__":
    raise SystemExit(main())
