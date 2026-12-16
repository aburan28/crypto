#!/usr/bin/env python3
"""Iteration-3 frozen protocol (PROTOCOL.md): amortized shared-setup IC vs
matched rho. Per instance: k=20 targets, shared base+graph (fixed base seed)
with workers=4 + sharded x4 build; per-target reference arm (iteration-2
ratchet pattern); rho 5 reps per target. Writes raw_amortized.json and
summary_amortized.json. Every number [pcc:unverified].
"""
import json
import statistics
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
RUNNER = HERE.parent / "prime_ic_parallel_20261209" / "runner"

INSTANCES = [
    ("A", 2147483647, 24, 24, 24301, list(range(740001, 740021))),
    ("B", 2147483647, 48, 32, 24301, list(range(741001, 741021))),
    ("C", 17179869143, 48, 32, 24301, list(range(742001, 742021))),
]
# per-target reference arm per instance: (workers, build)
REF_ARM = {"A": (4, 1), "B": (4, 4), "C": (4, 4)}

prior = set()
for f in (HERE.parent / "prime_ic_parallel_20261209" / "PROTOCOL.md",):
    pass
clash = [s for _i, _p, _a, _b, _bs, seeds in INSTANCES for s in seeds
         if s in {730001, 731001, 732001} or 730001 <= s <= 730020
         or 731001 <= s <= 731020 or 732001 <= s <= 732020]
if clash:
    sys.exit(f"seed clash with iteration-1/2 manifests: {clash[:5]}")

if not RUNNER.exists():
    sys.exit("runner missing")

rows = []
for inst, p, a, b, baseseed, seeds in INSTANCES:
    for seed in seeds:
        # shared-setup arm
        cmd = ["bash", "-c",
               f"ulimit -v 1048576; exec timeout 120s {RUNNER} {seed} {p} {a} {b} "
               f"4 4 par {a + 1} {baseseed}"]
        r = subprocess.run(cmd, capture_output=True, text=True)
        got = [json.loads(ln) for ln in r.stdout.splitlines() if ln.startswith("{")]
        ic = next((x for x in got if x.get("arm") == "icpar"), None)
        if ic is None or not ic.get("verified") or not ic.get("fixture_match"):
            rows.append({"instance": inst, "seed": seed, "arm": "shared",
                         "arm_failure": True, "exit_code": r.returncode})
            continue
        ic["arm"] = "shared"
        ic["instance"] = inst
        rows.append(ic)
        for rho in [x for x in got if x.get("arm") == "rho"]:
            rho["instance"] = inst
            rho["arm_label"] = "shared"
            rows.append(rho)
        # per-target reference arm
        w, build = REF_ARM[inst]
        cmd = ["bash", "-c",
               f"ulimit -v 1048576; exec timeout 120s {RUNNER} {seed} {p} {a} {b} "
               f"{w} {build} par"]
        r = subprocess.run(cmd, capture_output=True, text=True)
        got = [json.loads(ln) for ln in r.stdout.splitlines() if ln.startswith("{")]
        ic = next((x for x in got if x.get("arm") == "icpar"), None)
        if ic is None or not ic.get("verified") or not ic.get("fixture_match"):
            rows.append({"instance": inst, "seed": seed, "arm": "pertarget",
                         "arm_failure": True, "exit_code": r.returncode})
            continue
        ic["arm"] = "pertarget"
        ic["instance"] = inst
        rows.append(ic)

summary = {"instances": {}, "invariance_failures": []}
for inst, p, a, b, baseseed, seeds in INSTANCES:
    sh = [r for r in rows if r.get("instance") == inst and r.get("arm") == "shared"
          and not r.get("arm_failure")]
    pt = [r for r in rows if r.get("instance") == inst and r.get("arm") == "pertarget"
          and not r.get("arm_failure")]
    rho = [r for r in rows if r.get("instance") == inst and r.get("arm") == "rho"
           and r.get("verified")]
    by_seed = {}
    for r in rho:
        by_seed.setdefault(r["seed"], []).append(r["online_ms"])
    entries = {r["entries"] for r in sh}
    if len(entries) != 1:
        summary["invariance_failures"].append((inst, "entries differ", sorted(entries)[:4]))
    setups = [r["fb_ms"] + r["graph_ms"] for r in sh]
    shared_setup = statistics.median(setups) if setups else None
    k = len(sh)
    amort = ((shared_setup + sum(r["online_ms"] for r in sh)) / k
             if shared_setup is not None and k else None)
    ratios_a = []
    for r in sh:
        rm = statistics.median(by_seed.get(r["seed"], [0]))
        if rm > 0 and amort is not None:
            ratios_a.append(amort / rm)
    ratios_single = []
    if shared_setup is not None:
        for r in sh:
            rm = statistics.median(by_seed.get(r["seed"], [0]))
            if rm > 0:
                ratios_single.append((shared_setup + r["online_ms"]) / rm)
    ratios_p, colds_p, onl_s, colds_s = [], [], [], []
    for r in pt:
        rm = statistics.median(by_seed.get(r["seed"], [0]))
        if rm > 0:
            ratios_p.append(r["cold_ms"] / rm)
            colds_p.append(r["cold_ms"])
    for r in sh:
        onl_s.append(r["online_ms"])
        rm = statistics.median(by_seed.get(r["seed"], [0]))
        if rm > 0:
            colds_s.append(r["cold_ms"] / rm)
    rho_med = statistics.median([statistics.median(v) for v in by_seed.values()]) if by_seed else None
    summary["instances"][inst] = {
        "k": len(sh),
        "shared_setup_ms": shared_setup,
        "median_shared_online_ms": statistics.median(onl_s) if onl_s else None,
        "median_amortized_cold_ms": amort,
        "median_ratio_amortized_over_rho": statistics.median(ratios_a) if ratios_a else None,
        "count_amortized_below_1": sum(1 for x in ratios_a if x < 1),
        "median_sharedbuild_single_target_cold_ms":
            (shared_setup + statistics.median(onl_s))
            if shared_setup is not None and onl_s else None,
        "median_ratio_sharedbuild_single_target_over_rho":
            statistics.median(ratios_single) if ratios_single else None,
        "median_ratio_pertarget_over_rho": statistics.median(ratios_p) if ratios_p else None,
        "median_pertarget_cold_ms": statistics.median(colds_p) if colds_p else None,
        "rho_cold_ms": rho_med,
    }

(HERE / "raw_amortized.json").write_text(json.dumps(rows))
(HERE / "summary_amortized.json").write_text(json.dumps(summary, indent=1))
print(json.dumps(summary, indent=1))
