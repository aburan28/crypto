#!/usr/bin/env python3
"""Run one command and record wait4 resource usage as deterministic JSON."""
import json
import os
import sys
import time

if len(sys.argv) < 3:
    raise SystemExit("usage: resource_time.py OUTPUT COMMAND [ARG ...]")

output, command = sys.argv[1], sys.argv[2:]
start = time.monotonic_ns()
pid = os.fork()
if pid == 0:
    try:
        os.execvp(command[0], command)
    except BaseException as exc:
        print(f"resource_time exec failed: {exc}", file=sys.stderr)
        os._exit(127)

_, status, usage = os.wait4(pid, 0)
elapsed = (time.monotonic_ns() - start) / 1_000_000_000
if os.WIFEXITED(status):
    code = os.WEXITSTATUS(status)
elif os.WIFSIGNALED(status):
    code = 128 + os.WTERMSIG(status)
else:
    code = 125

receipt = {
    "command": command,
    "wall_seconds": elapsed,
    "user_seconds": usage.ru_utime,
    "system_seconds": usage.ru_stime,
    "max_rss_kib": usage.ru_maxrss,
    "exit_code": code,
}
with open(output, "x", encoding="utf-8") as handle:
    json.dump(receipt, handle, sort_keys=True, separators=(",", ":"))
    handle.write("\n")
raise SystemExit(code)
