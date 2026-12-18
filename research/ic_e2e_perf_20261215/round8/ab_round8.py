#!/usr/bin/env python3
"""Round-8 A/B: memoize the `m_can_decompose` verdict in
`FrobeniusFactorBase.derived` (cand) vs the round-7 binary (base).

The round-8 change cuts the second collector construction's sumset layer
walk: a workflow builds two `RelationCollector`s over the same factor base
with the same summand count, so the verdict is now cached and the logs
extension reuses it.  The effect is on the precompute path, so this
measures the gate's own crossover numerator
`ic_whole = precompute + pair_table + descent_total` parsed from each
run's report, plus the process wall and the rho-crossover verdict.  Rho
stays on so the baseline stage prices descent; rho adds the same fixed
cost to both arms.

Decision metrics: paired per-rung ic_whole ratios (deterministic stage
timers) and counter equality.  Process walls are directional only (shared
co-tenant-noisy host).  The crossover `ic_whole < rho` is reported but one
round of memoization is not expected to cross on its own.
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
    "base": f"{EV}/candidate/ic-merged-round7",
    "cand": f"{WT}/target/release/ic",
}
RUNGS = {
    "k0n31": f"{WT}/docs/ic/params/k0n31.json",
    "k0n41-subgroup-wide": f"{WT}/docs/ic/params/k0n41-subgroup-wide.json",
    "k0n53-subgroup-wide": f"{WT}/docs/ic/params/k0n53-subgroup-wide.json",
}
ROUNDS = int(sys.argv[1]) if len(sys.argv) > 1 else 5


def baseline_block(report_path):
    try:
        rep = json.load(open(report_path))
    except Exception:
        return None
    for st in rep.get("stages", []):
        if st.get("stage") == "baseline" and "vs_rho" in st:
            return st["vs_rho"]
    return None


def ic_whole(report_path):
    vs = baseline_block(report_path)
    if not vs:
        return None
    ic = vs["ic"]
    return (ic["precompute_seconds"] + ic["pair_table_seconds"]
            + ic["descent_seconds_total"])


def crossing(report_path):
    vs = baseline_block(report_path)
    if not vs:
        return None
    return vs.get("verdict", {}).get("whole_process_crossover")


def rho_total(report_path):
    vs = baseline_block(report_path)
    return vs["rho"]["seconds_total"] if vs else None


def counters(report_path):
    try:
        rep = json.load(open(report_path))
    except Exception:
        return None
    out = {}
    for st in rep.get("stages", []):
        if st.get("stage") == "collect":
            out["relations_total"] = st.get("relations_total")
            out["trials_total"] = st.get("trials_total")
            out["summands_scanned_total"] = st.get("summands_scanned_total")
        if st.get("stage") == "logs":
            out["relations"] = st.get("relations")
            out["rejected"] = st.get("rejected")
            out["duplicates"] = st.get("duplicates")
    return out


per = {"base": [], "cand": []}
tim = {"base": [], "cand": []}
cross = {"base": [], "cand": []}
cnt_mismatch = 0
for rung, params in RUNGS.items():
    for rnd in range(ROUNDS):
        for arm in ("base", "cand"):
            d = f"/tmp/opencode/r8-run-{rung}-{rnd}-{arm}"
            subprocess.run(["rm", "-rf", d], check=True)
            subprocess.run(["rm", "-f", f"{d}.json"], check=True)
            t0 = time.monotonic()
            r = subprocess.run(
                [ARMS[arm], "workflow", "--params", params, "--dir", d,
                 "--out", f"{d}.json", "--json"],
                capture_output=True,
                env=dict(os.environ, RAYON_NUM_THREADS="1"))
            wall = time.monotonic() - t0
            if r.returncode != 0:
                print(f"{rung} r{rnd} {arm}: FAIL rc={r.returncode} {r.stderr.decode()[-200:]}")
                continue
            per[arm].append((rung, wall))
            w = ic_whole(f"{d}.json")
            if w:
                tim[arm].append((rung, w))
            cx = crossing(f"{d}.json")
            if cx is not None:
                cross[arm].append((rung, cx))
            print(f"{rung} r{rnd} {arm}: wall {wall:.3f}s"
                  + (f"  ic_whole {w:.5f}s  rho {rho_total(f'{d}.json'):.5f}s  cross {cx}" if w else "  (no baseline)"))

print()
for rung in RUNGS:
    for rnd in range(ROUNDS):
        b, c = f"/tmp/opencode/r8-run-{rung}-{rnd}-base.json", f"/tmp/opencode/r8-run-{rung}-{rnd}-cand.json"
        if os.path.exists(b) and os.path.exists(c):
            cb, cc = counters(b), counters(c)
            if cb is not None and cc is not None and cb != cc:
                cnt_mismatch += 1
                print(f"COUNTER MISMATCH {rung} r{rnd}: {cb} != {cc}")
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
              f"  paired cand/base ratio median {statistics.median([c / b for c, b in zip(ct, bt)]):.3f}"
              f"  ({sum(c < b for c, b in zip(ct, bt))}/{len(bt)} wins)")
    bc = [x for r, x in cross["cand"] if r == rung]
    if bc:
        print(f"{rung} cand crossing (ic_whole < rho): {sum(bc)}/{len(bc)}")
