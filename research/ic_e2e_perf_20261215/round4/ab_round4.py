#!/usr/bin/env python3
"""Round-3 A/B: process wall of the workflow (rho off) on the rungs the
startup binary hash dominates.  Interleaved rounds; prints per-round walls
and the paired ratios."""
import json, os, statistics, subprocess, sys, time

WT = "/home/adamburan/work/crypto-ic-e2e-perf-20261214"
ARMS = {
    "base": f"{WT}/research/ic_e2e_perf_20261215/candidate/ic-merged-round3",
    "cand": f"{WT}/target/release/ic",
}
RUNGS = ["k0n31", "k0n41-subgroup-wide", "k0n53-subgroup-wide"]
ROUNDS = int(sys.argv[1]) if len(sys.argv) > 1 else 5

def prep(rung):
    p = json.load(open(f"{WT}/docs/ic/params/{rung}.json"))
    p["baseline"] = {"rho": False}
    path = f"/tmp/opencode/wall-{rung}-nrho.json"
    json.dump(p, open(path, "w"), indent=1)
    return path

results = {}
for rung in RUNGS:
    params = prep(rung)
    per = {"base": [], "cand": []}
    for rnd in range(ROUNDS):
        for arm in ("base", "cand"):
            d = f"/tmp/opencode/wall-run-{rung}-{rnd}-{arm}"
            subprocess.run(["rm", "-rf", d], check=True)
            subprocess.run(["rm", "-f", f"{d}.json"], check=True)
            t0 = time.monotonic()
            rc = subprocess.run(
                [ARMS[arm], "workflow", "--params", params, "--dir", d,
                 "--out", f"{d}.json", "--json"],
                capture_output=True).returncode
            wall = time.monotonic() - t0
            if rc != 0:
                print(f"{rung} r{rnd} {arm}: FAIL rc={rc}", file=sys.stderr)
                per[arm].append(float("nan"))
            else:
                per[arm].append(wall)
    results[rung] = per
    print(f"{rung}:")
    for arm in ("base", "cand"):
        v = per[arm]
        med = statistics.median(v)
        print(f"  {arm}: median {med:.3f}s  min {min(v):.3f}  rounds {[round(x,3) for x in v]}")
    pairs = [(b, c) for b, c in zip(per["base"], per["cand"]) if b == b and c == c]
    if pairs:
        ratios = [c / b for b, c in pairs]
        print(f"  paired cand/base: median {statistics.median(ratios):.3f}  "
              f"abs saved median {statistics.median([b - c for b, c in pairs]):.3f}s")
