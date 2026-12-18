#!/usr/bin/env python3
"""Render the §10 A/B chart for the elliptic-net L½ fast-path tuning (PR #8568).

Reads the per-run stderr/stdout files written by run_ab.sh and the
isolated_bench JSONL records, and renders chart.svg / chart.png /
chart.pdf plus chart-data.csv.  Panel 1: probe ms/iter per round, base vs
tuned, with the A/A rounds shown as base-vs-base pairs.  Panel 2: the
canonical fast_ledger_wall_clock fast-path column (min ms) per interleaved
round.  Only recorded values are plotted; every number in the caption is a
recorded value or a derived ratio labelled as such.

Usage: make_chart.py <ab_runs_dir> <ab_records.jsonl> <outdir>
"""
import csv
import json
import re
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

runs_dir = Path(sys.argv[1])
records_path = Path(sys.argv[2])
outdir = Path(sys.argv[3])
outdir.mkdir(parents=True, exist_ok=True)

# ---- parse isolated_bench records ------------------------------------------
recs = {}
for line in records_path.read_text().splitlines():
    r = json.loads(line)
    run = r.get("run", {})
    recs[r["label"]] = {
        "wall_s": run.get("wall_seconds"),
        "other_cpu_s": run.get("other_cpu_seconds"),
        "contended": run.get("contended"),
        "exit": run.get("exit_status"),
    }

# ---- parse probe runs --------------------------------------------------------
probe = {}
sinks = set()
for label, meta in recs.items():
    if not (label.startswith("aa_") or label.startswith("ab_")):
        continue
    err = (runs_dir / f"{label}.err").read_text()
    m = re.search(r"iterations in ([\d.]+) ms \(([\d.]+) ms/iter\), sink=(\d+)", err)
    if not m:
        continue
    probe[label] = {"ms": float(m.group(2)), "sink": int(m.group(3))}
    sinks.add(int(m.group(3)))

# ---- parse wall-clock test runs ----------------------------------------------
wc = {}
for label, meta in recs.items():
    if not label.startswith("wc_"):
        continue
    out = (runs_dir / f"{label}.out").read_text()
    for line in out.splitlines():
        if line.startswith("| F"):
            cells = [c.strip() for c in line.strip("|").split("|")]
            # | instance | query | merged | fast (min, spread) | ratio |
            if len(cells) >= 4:
                m = re.match(r"([\d.]+) \(x([\d.]+)\)", cells[3])
                if m:
                    wc.setdefault(label, {})[cells[0]] = float(m.group(1))

# ---- chart-data.csv ----------------------------------------------------------
with open(outdir / "chart-data.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["workload", "label", "arm", "ms_per_iter_or_min_ms", "sink",
                "contended", "other_cpu_seconds", "exit_status"])
    for label in sorted(probe):
        arm = "base" if "base" in label else "tuned"
        w.writerow(["probe_f8191", label, arm, probe[label]["ms"],
                    probe[label]["sink"], recs[label]["contended"],
                    recs[label]["other_cpu_s"], recs[label]["exit"]])
    for label in sorted(wc):
        arm = "base" if "base" in label else "tuned"
        for inst, v in wc[label].items():
            w.writerow(["wall_clock_fast_path", label, arm, v, "",
                        recs[label]["contended"], recs[label]["other_cpu_s"],
                        recs[label]["exit"]])

# ---- figure ------------------------------------------------------------------
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.2))

# Panel 1: probe rounds
xs, ys_base, ys_tuned = [], [], []
for r in range(1, 8):
    b = probe.get(f"ab_r{r}_base")
    t = probe.get(f"ab_r{r}_tuned")
    if b and t:
        xs.append(r)
        ys_base.append(b["ms"])
        ys_tuned.append(t["ms"])
ax1.plot(xs, ys_base, "o-", color="#888", label="baseline (frozen)")
ax1.plot(xs, ys_tuned, "s-", color="#c44", label="tuned (PR #8568)")
aa_x, aa_y = [], []
for r in range(1, 6):
    for lbl in (f"aa_r{r}_base1", f"aa_r{r}_base2"):
        p = probe.get(lbl)
        if p:
            aa_x.append(-r)
            aa_y.append(p["ms"])
ax1.plot(aa_x, aa_y, "x", color="#448", markersize=5, label="A/A (base vs base)")
ax1.axvline(0.5, color="#448", lw=0.6, ls=":")
ax1.set_xticks(list(range(-5, 8)))
ax1.set_xticklabels([f"{r}" for r in range(-5, 8)])
ax1.set_ylabel("ms per iteration (F8191 fast path)")
ax1.set_xlabel("round (negative = A/A, positive = ABAB interleaved)")
ax1.set_title("Probe A/B: 500 iterations, output pinned")
ax1.legend()
ax1.grid(alpha=0.3)

# Panel 2: wall-clock test fast-path column
insts = sorted({i for d in wc.values() for i in d})
short = {
    "F47 r=49 (toy a=2, B=3)": "F47 toy",
    "F8191 r=4063 (n=16: a=4, B=17)": "F8191",
    "F12289 r=2435 (n=16: a=4, B=17)": "F12289",
}
for inst in insts:
    jb, jt = [], []
    jb_v, jt_v = [], []
    for r in range(1, 4):
        b = wc.get(f"wc_r{r}_base", {}).get(inst)
        t = wc.get(f"wc_r{r}_tuned", {}).get(inst)
        if b is not None:
            jb.append(r)
            jb_v.append(b)
        if t is not None:
            jt.append(r)
            jt_v.append(t)
    if jb:
        ax2.plot(jb, jb_v, "o-", color="#666", label=f"{short.get(inst, inst)} base")
    if jt:
        ax2.plot(jt, jt_v, "s--", color="#c44", label=f"{short.get(inst, inst)} tuned")
ax2.set_xticks([1, 2, 3])
ax2.set_ylabel("fast path min ms (5 internal rounds)")
ax2.set_xlabel("interleaved round")
ax2.set_title("Canonical wall-clock test (fast path)")
ax2.legend(fontsize=7, ncol=2)
ax2.grid(alpha=0.3)

fig.suptitle("elliptic-net L½ fast-path tuning (PR #8568) — §10 isolated A/B, host wrx90, 2026-12-18",
             fontsize=10)
fig.tight_layout(rect=(0, 0, 1, 0.95))
fig.savefig(outdir / "chart.svg")
fig.savefig(outdir / "chart.png", dpi=200)
fig.savefig(outdir / "chart.pdf")
print(f"sinks: {sorted(sinks)}")
print(f"probe runs: {len(probe)}, wall-clock instances: {insts}")
print("wrote chart.svg/chart.png/chart.pdf/chart-data.csv to", outdir)
