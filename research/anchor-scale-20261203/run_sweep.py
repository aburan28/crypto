#!/usr/bin/env python3
"""Scaling sweep for anchor64: fixed B=1536 (48 anchors x 32 strides), 1024 targets.

Records load1 before/after each run. A point is 'discarded' if either load1 > 25
(and abandoned immediately if load1 > 40). Writes one JSON per run under runs/.
"""
import json
import os
import subprocess
import sys
import time

BIN = "/Users/adamburan/ic-work/crypto/research/anchor64_20261201/anchor64"
OUT = "/Users/adamburan/ic-work/crypto/research/anchor-scale-20261203/runs"
P_HI = 40.0   # abort
P_DISCARD = 25.0

# nearest primes to 2^31..2^39 (odd, and p < 2^63 for single-limb Montgomery)
PVALS = [
    (1, 2147483647),    # 2^31 - 1   (reference default)
    (2, 4294967291),    # 2^32 - 5
    (3, 8589934583),    # nearest prime below 2^33
    (4, 17179869143),   # nearest prime below 2^34
    (5, 34359738337),   # nearest prime below 2^35
    (6, 68719476731),   # nearest prime below 2^36
    (7, 137438953447),  # nearest prime below 2^37
    (8, 274877906899),  # nearest prime below 2^38
    (9, 549755813881),  # nearest prime below 2^39
    (10, 1099511627689),  # nearest prime below 2^40
    (11, 2199023255531),  # nearest prime below 2^41
    (12, 4398046511093),  # nearest prime below 2^42 (expected timeout at 120 s)
]


def load1():
    return os.getloadavg()[0]


def run_one(exp, p, rep, timeout=120):
    args = [BIN, "--p", str(p), "--seed", "20261123", "--targets", "1024",
            "--anchors", "48", "--strides", "32"]
    lb = load1()
    rec = {"exp": exp, "p": p, "rep": rep, "cmd": " ".join(args),
           "load_before": lb, "ts": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}
    if lb > P_HI:
        rec.update(status="aborted_load", note=f"load1 {lb:.2f} > {P_HI}")
        return rec
    t0 = time.time()
    try:
        cp = subprocess.run(args, capture_output=True, text=True, timeout=timeout)
        rec["status"] = "ok" if cp.returncode == 0 else "exit_nonzero"
        rec["exit"] = cp.returncode
        rec["stdout"] = cp.stdout.strip()
        rec["stderr"] = cp.stderr.strip()[-2000:]
    except subprocess.TimeoutExpired as e:
        rec["status"] = "timeout"
        rec["stdout"] = (e.stdout or b"").decode() if isinstance(e.stdout, bytes) else (e.stdout or "")
    rec["wall_s"] = round(time.time() - t0, 3)
    rec["load_after"] = load1()
    rec["discarded"] = rec["load_before"] > P_DISCARD or rec["load_after"] > P_DISCARD
    if rec["status"] != "ok":
        rec["discarded"] = True
    return rec


def main():
    reps = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    only = sys.argv[2:] if len(sys.argv) > 2 else None
    os.makedirs(OUT, exist_ok=True)
    for exp, p in PVALS:
        if only and str(exp) not in only:
            continue
        for rep in range(1, reps + 1):
            rec = run_one(exp, p, rep)
            path = os.path.join(OUT, f"e{exp}_p{p}_r{rep}.json")
            with open(path, "w") as f:
                json.dump(rec, f, indent=1)
            print(f"e{exp} p={p} r{rep} status={rec['status']} "
                  f"load={rec.get('load_before',0):.1f}->{rec.get('load_after',0):.1f} "
                  f"wall={rec.get('wall_s')} disc={rec.get('discarded')}", flush=True)
            if rec["status"] == "aborted_load":
                print("ABORT: load above hard limit", flush=True)
                return
            time.sleep(1)


if __name__ == "__main__":
    main()
