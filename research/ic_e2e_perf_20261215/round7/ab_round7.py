#!/usr/bin/env python3
"""Round-7 A/B: rayon pool capped at 8 in workflow (cand) vs default all-core
pool (base, round-6 binary).

The round-7 change moves per-target descent walls AND the precompute stage
walls (both rayon-affected), so this measures the full crossover numerator
`ic_whole = precompute + pair_table + descent_total` parsed from each run's
report (the gate's own wall_of quantity), plus the process wall.  Rho stays
on so the baseline stage prices descent; rho adds the same fixed cost to
both arms.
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
    "base": f"{EV}/candidate/ic-merged-round6",
    "cand": f"{WT}/target/release/ic",
}
RUNGS = {
    "k0n31": f"{WT}/docs/ic/params/k0n31.json",
    "k0n41-subgroup-wide": f"{WT}/docs/ic/params/k0n41-subgroup-wide.json",
    "k0n53-subgroup-wide": f"{WT}/docs/ic/params/k0n53-subgroup-wide.json",
}
ROUNDS = int(sys.argv[1]) if len(sys.argv) > 1 else 5


def ic_whole(report_path):
    try:
        rep = json.load(open(report_path))
    except Exception:
        return None
    for st in rep.get("stages", []):
        if st.get("stage") == "baseline" and "vs_rho" in st:
            ic = st["vs_rho"]["ic"]
            return (ic["precompute_seconds"] + ic["pair_table_seconds"]
                    + ic["descent_seconds_total"]), ic
    return None


per = {"base": [], "cand": []}
tim = {"base": [], "cand": []}
cnt_mismatch = 0
for rung, params in RUNGS.items():
    for rnd in range(ROUNDS):
        for arm in ("base", "cand"):
            d = f"/tmp/opencode/r7-run-{rung}-{rnd}-{arm}"
            subprocess.run(["rm", "-rf", d], check=True)
            subprocess.run(["rm", "-f", f"{d}.json"], check=True)
            t0 = time.monotonic()
            r = subprocess.run(
                [ARMS[arm], "workflow", "--params", params, "--dir", d,
                 "--out", f"{d}.json", "--json"],
                capture_output=True)
            wall = time.monotonic() - t0
            if r.returncode != 0:
                print(f"{rung} r{rnd} {arm}: FAIL rc={r.returncode} {r.stderr.decode()[-200:]}")
                continue
            per[arm].append((rung, wall))
            w = ic_whole(f"{d}.json")
            if w:
                tim[arm].append((rung, w[0]))
            print(f"{rung} r{rnd} {arm}: wall {wall:.3f}s"
                  + (f"  ic_whole {w[0]:.5f}s" if w else "  (no baseline)"))

# Counter pin check: collect/logs counters must be identical across arms.
def counters(report_path):
    rep = json.load(open(report_path))
    out = {}
    for st in rep.get("stages", []):
        if st.get("stage") == "collect":
            out["relations_total"] = st.get("relations_total")
            out["trials_total"] = st.get("trials_total")
            out["summands"] = st.get("summands_scanned_total")
        if st.get("stage") == "logs":
            out["relations"] = st.get("relations")
            out["rejected"] = st.get("rejected")
    return out

print()
for rung in RUNGS:
    for rnd in range(ROUNDS):
        b, c = f"/tmp/opencode/r7-run-{rung}-{rnd}-base.json", f"/tmp/opencode/r7-run-{rung}-{rnd}-cand.json"
        if os.path.exists(b) and os.path.exists(c):
            try:
                if counters(b) != counters(c):
                    cnt_mismatch += 1
                    print(f"COUNTER MISMATCH {rung} r{rnd}: {counters(b)} != {counters(c)}")
            except Exception as e:
                print(f"counter check failed {rung} r{rnd}: {e}")
print(f"counter mismatches: {cnt_mismatch}")
print()
for rung in RUNGS:
    bw = [w for r, w in per["base"] if r == rung]
    cw = [w for r, w in per["cand"] if r == rung]
    if bw and cw:
        print(f"{rung} wall: base median {statistics.median(bw):.3f}s  cand median {statistics.median(cw):.3f}s"
              f"  paired cand/base median {statistics.median([c / b for c, b in zip(cw, bw)]):.3f}"
              f"  ({sum(c < b for c, b in zip(cw, bw))}/{len(bw)} wins)")
    bt = [t for r, t in tim["base"] if r == rung]
    ct = [t for r, t in tim["cand"] if r == rung]
    if bt and ct:
        print(f"{rung} ic_whole: base median {statistics.median(bt):.5f}s  cand median {statistics.median(ct):.5f}s"
              f"  paired ratio median {statistics.median([c / b for c, b in zip(ct, bt)]):.3f}"
              f"  ({sum(c < b for c, b in zip(ct, bt))}/{len(bt)} wins)")