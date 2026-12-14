#!/usr/bin/env python3
"""Portable wall/CPU/RSS receipt wrapper for the H124 entry point."""

from __future__ import annotations

import json
import resource
import subprocess
import sys
import time


def main() -> int:
    if len(sys.argv) < 4 or sys.argv[2] != "--":
        raise SystemExit("usage: h124_time.py RECEIPT.json -- COMMAND [ARG ...]")
    receipt_path = sys.argv[1]
    command = sys.argv[3:]
    before = resource.getrusage(resource.RUSAGE_CHILDREN)
    started = time.perf_counter_ns()
    completed = subprocess.run(command, check=False)
    elapsed = time.perf_counter_ns() - started
    after = resource.getrusage(resource.RUSAGE_CHILDREN)
    receipt = {
        "format": "h124-command-timing-v1",
        "command": command,
        "exit_status": completed.returncode,
        "wall_ns": elapsed,
        "user_cpu_s": after.ru_utime - before.ru_utime,
        "system_cpu_s": after.ru_stime - before.ru_stime,
        "max_rss_kib": after.ru_maxrss,
    }
    with open(receipt_path, "w", encoding="utf-8") as handle:
        json.dump(receipt, handle, indent=2, sort_keys=True)
        handle.write("\n")
    return completed.returncode


if __name__ == "__main__":
    raise SystemExit(main())
