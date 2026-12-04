#!/usr/bin/env python3
"""Run a command, record wall seconds, max RSS (KiB) and exit status of the child tree to <name>.meta.json."""
import json, os, subprocess, sys, time
meta, cmd = sys.argv[1], sys.argv[2:]
t0 = time.time(); p = subprocess.Popen(cmd); _, status, ru = os.wait4(p.pid, 0)
json.dump({"cmd": " ".join(cmd), "wall_s": round(time.time() - t0, 3), "max_rss_kib": ru.ru_maxrss,
           "exit_status": os.waitstatus_to_exitcode(status)}, open(meta, "w"), indent=1)
sys.exit(0)
