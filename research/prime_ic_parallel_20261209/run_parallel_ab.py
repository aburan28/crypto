#!/usr/bin/env python3
"""Frozen iteration-2 paired A/B (PROTOCOL.md, research/prime_ic_parallel_20261209).

Arms: inc = serial build + mirror collect_relations (iteration-1 incumbent,
WALKS=4); pw1/pw4 = serial build + parallel walk chains at workers 1/4;
sh4pw4 = sharded x4 build + parallel walk chains at workers 4. Instances A
(24x24) and B (48x32) @ 2^31-1, the iteration-1 frozen seeds, 20 each. Rho
arm re-run per seed (5 reps) inside every runner invocation; the driver
asserts rho rows are identical across arms for the same seed (deterministic
rng) and that all arms recover the same d per seed.

Writes raw_parallel_ab.json (all rows) and summary_parallel_ab.json
(medians, paired ratios = distance to rho, counts below 1, invariance
results). Every number [pcc:unverified]; single host, one process per
target, 120 s cap.
"""
import json
import statistics
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent

INSTANCES = [
    ("A", 2147483647, 24, 24, list(range(730001, 730021))),
    ("B", 2147483647, 48, 32, list(range(731001, 731021))),
]
ARMS = [
    ("inc", 1, 1, True),
    ("pw1", 1, 1, False),
    ("pw4", 4, 1, False),
    ("sh4pw4", 4, 4, False),
]

runner = HERE / "runner"
if not runner.exists():
    sys.exit("runner missing: run make_parallel_runner.py and compile it")

rows = []
for inst, p, a, b, seeds in INSTANCES:
    for seed in seeds:
        per_arm = {}
        for arm, w, build, inc in ARMS:
            cmd = ["bash", "-c",
                   f"ulimit -v 1048576; exec timeout 120s {runner} {seed} {p} {a} {b} "
                   f"{w} {build} {'inc' if inc else 'par'}"]
            r = subprocess.run(cmd, capture_output=True, text=True)
            got = [json.loads(ln) for ln in r.stdout.splitlines() if ln.startswith("{")]
            if not got:
                rows.append({"instance": inst, "seed": seed, "arm": arm,
                             "arm_failure": True, "exit_code": r.returncode,
                             "stderr": r.stderr.strip()[-300:]})
                continue
            ic = next((x for x in got if x.get("arm") == "icpar"), None)
            if ic is None or not ic.get("verified") or not ic.get("fixture_match"):
                rows.append({"instance": inst, "seed": seed, "arm": arm,
                             "arm_failure": True, "exit_code": r.returncode,
                             "ic": ic})
                continue
            ic["arm_label"] = arm
            ic["instance"] = inst
            rows.append(ic)
            for rho in [x for x in got if x.get("arm") == "rho"]:
                rho["arm_label"] = arm
                rho["instance"] = inst
                rows.append(rho)
            per_arm[arm] = ic

# Invariance: same d across arms per seed; rho rows identical across arms.
inv_fail = []
for inst, p, a, b, seeds in INSTANCES:
    for seed in seeds:
        ds = {r["arm_label"]: r["d"] for r in rows
              if r.get("instance") == inst and r.get("seed") == seed
              and r.get("arm") == "icpar" and not r.get("arm_failure")}
        if len(set(ds.values())) != 1 or len(ds) != len(ARMS):
            inv_fail.append((inst, seed, ds))
        rhos = [[(x["rep"], x["d"], x["iterations"]) for x in rows
                 if x.get("instance") == inst and x.get("seed") == seed
                 and x.get("arm") == "rho" and x.get("arm_label") == arm]
                for arm, _w, _b, _i in ARMS]
        if any(rh != rhos[0] for rh in rhos):
            inv_fail.append((inst, seed, "rho mismatch"))

summary = {"invariance_failures": inv_fail, "instances": {}}
for inst, p, a, b, seeds in INSTANCES:
    summary["instances"][inst] = {}
    for arm, _w, _b, _i in ARMS:
        ic = [r for r in rows if r.get("instance") == inst and r.get("arm") == "icpar"
              and r.get("arm_label") == arm and not r.get("arm_failure")]
        rho = [r for r in rows if r.get("instance") == inst and r.get("arm") == "rho"
               and r.get("arm_label") == arm and r.get("verified")]
        by_seed = {}
        for r in rho:
            by_seed.setdefault(r["seed"], []).append(r["online_ms"])
        ratios_o, ratios_c, colds, onlines, trials, hits = [], [], [], [], [], []
        for r in ic:
            rm = statistics.median(by_seed.get(r["seed"], [0]))
            if rm <= 0:
                continue
            ratios_o.append(r["online_ms"] / rm)
            ratios_c.append(r["cold_ms"] / rm)
            colds.append(r["cold_ms"])
            onlines.append(r["online_ms"])
            trials.append(r["relation_trials"])
            hits.append(r["hits"])
        summary["instances"][inst][arm] = {
            "targets_ok": len(ic),
            "median_cold_ms": statistics.median(colds) if colds else None,
            "median_online_ms": statistics.median(onlines) if onlines else None,
            "median_ratio_cold_over_rho": statistics.median(ratios_c) if ratios_c else None,
            "median_ratio_online_over_rho": statistics.median(ratios_o) if ratios_o else None,
            "count_cold_below_1": sum(1 for x in ratios_c if x < 1),
            "count_online_below_1": sum(1 for x in ratios_o if x < 1),
            "median_trials": statistics.median(trials) if trials else None,
            "median_hits": statistics.median(hits) if hits else None,
        }

(HERE / "raw_parallel_ab.json").write_text(json.dumps(rows))
(HERE / "summary_parallel_ab.json").write_text(json.dumps(summary, indent=1))
print(json.dumps(summary, indent=1))
