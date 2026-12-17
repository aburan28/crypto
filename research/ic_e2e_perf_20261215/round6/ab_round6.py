#!/usr/bin/env python3
"""Round-6 A/B: state.json fsync dropped (cand) vs kept (base, round-5).

Measures process walls AND the crossover-relevant stage timers parsed from
each run's report: select+collect+logs elapsed (the `precompute` part of
ic_whole) plus pair_table_build_seconds.  rho off (walls only); the gate
run with rho on gives the crossover itself.
"""
import json
import os
import statistics
import subprocess
import sys
import time

WT = "/home/adamburan/work/crypto-ic-e2e-perf-20261214"
EV = f"{WT}/research/ic_e2e_perf_20261215"
ARMS = {
    "base": f"{EV}/candidate/ic-merged-round5",
    "cand": f"{EV}/candidate/ic-merged-round6",
}
RUNGS = ["k0n31", "k0n41-subgroup-wide", "k0n53-subgroup-wide"]
ROUNDS = int(sys.argv[1]) if len(sys.argv) > 1 else 5


def timers(report_path):
    try:
        rep = json.load(open(report_path))
    except Exception:
        return None
    out = {}
    for st in rep.get("stages", []):
        s = st.get("stage")
        if s in ("select", "collect", "logs") and "elapsed_seconds" in st:
            out[s] = st["elapsed_seconds"]
        if s == "collect":
            out["pair_table"] = st.get("pair_table_build_seconds", 0.0)
    if not out:
        return None
    out["precompute"] = out.get("select", 0) + out.get("collect", 0) + out.get("logs", 0)
    out["ic_timer_sum"] = out["precompute"] + out.get("pair_table", 0)
    return out


per = {"base": [], "cand": []}
tim = {"base": [], "cand": []}
for rung in RUNGS:
    p = f"/tmp/opencode/wall-{rung}-nrho.json"
    if not os.path.exists(p):
        p = f"/tmp/opencode/{rung}-nrho.json"
    for rnd in range(ROUNDS):
        for arm in ("base", "cand"):
            d = f"/tmp/opencode/r6-run-{rung}-{rnd}-{arm}"
            subprocess.run(["rm", "-rf", d], check=True)
            subprocess.run(["rm", "-f", f"{d}.json"], check=True)
            t0 = time.monotonic()
            r = subprocess.run(
                [ARMS[arm], "workflow", "--params", p, "--dir", d,
                 "--out", f"{d}.json", "--json"],
                capture_output=True)
            wall = time.monotonic() - t0
            if r.returncode != 0:
                print(f"{rung} r{rnd} {arm}: FAIL rc={r.returncode} {r.stderr.decode()[-200:]}")
                continue
            per[arm].append((rung, wall))
            t = timers(f"{d}.json")
            if t:
                tim[arm].append((rung, t))
            print(f"{rung} r{rnd} {arm}: wall {wall:.3f}s"
                  + (f"  precompute {t['precompute']:.4f}s  ic_timer_sum {t['ic_timer_sum']:.4f}s" if t else ""))

print()
for rung in RUNGS:
    bw = [w for r, w in per["base"] if r == rung]
    cw = [w for r, w in per["cand"] if r == rung]
    if bw and cw:
        print(f"{rung} wall: base median {statistics.median(bw):.3f}s  cand median {statistics.median(cw):.3f}s"
              f"  paired cand/base median {statistics.median([c / b for c, b in zip(cw, bw)]):.3f}"
              f"  ({sum(c < b for c, b in zip(cw, bw))}/{len(bw)} wins)")
    bt = [t["ic_timer_sum"] for r, t in tim["base"] if r == rung]
    ct = [t["ic_timer_sum"] for r, t in tim["cand"] if r == rung]
    if bt and ct:
        print(f"{rung} ic_timer_sum: base median {statistics.median(bt):.4f}s  cand median {statistics.median(ct):.4f}s"
              f"  paired ratio median {statistics.median([c / b for c, b in zip(ct, bt)]):.3f}"
              f"  ({sum(c < b for c, b in zip(ct, bt))}/{len(bt)} wins)")