#!/usr/bin/env python3
"""Step 1: break the counted cost of the parent's incumbent arms into components, from the parent's raw records
(../ic_binary_ksum_ecbench_20261201/sessions, 432 runs per arm per curve). Unit: GAE per sqrt(r) (S), mean over runs.
Priced native work (ecbench band PRICED set) is shown separately: S(w) = S0 + w * U. Output breakdown.json. [pcc:unverified]"""
import json, glob, math, collections, sys
PAR = "../ic_binary_ksum_ecbench_20261201"
PRICED = ("lookups", "row_ops", "target_guard_probes", "table_insert_attempts")
ARMS = ("k4-p-p0", "k5-p-p0", "rho-neg")
out = {"note": "[pcc:unverified] mean over 432 runs per arm per curve; S = GAE / sqrt(r); shares are of S0 (w = 0)", "curves": {}}
for b in (21, 24, 27):
    acc = collections.defaultdict(lambda: collections.defaultdict(float)); n = collections.Counter()
    for f in sorted(glob.glob(f"{PAR}/sessions/B{b}-r*/records.jsonl")):
        for l in open(f):
            r = json.loads(l); a = r["arm"]
            if a not in ARMS or r["outcome"]["status"] != "verified": continue
            sq = r["cost"]["total_gae"] / r["cost"]["s"]; d = acc[a]; n[a] += 1
            d["S0"] += r["cost"]["s"]
            for p in r["phases"]:
                nm = p["name"]; d["gae:" + nm] += p["gae"] / sq
                d[f"adds:{nm}"] += p["adds"] / sq; d[f"doubles:{nm}"] += p["doubles"] / sq; d[f"smults:{nm}"] += p["scalar_mults"] / sq
                for src in ("native", "work_native"):
                    for k, v in (p.get(src) or {}).items():
                        if k in PRICED: d[f"U:{nm}:{k}"] += v / sq; d["U"] += v / sq
                if nm == "relations":
                    d["walk_steps"] += (p["native"] or {}).get("walk_steps", 0) / sq
                    d["walk_mix_hashes(unpriced)"] += (p.get("work_native") or {}).get("walk_mix_hashes", 0) / sq
                    d["relations_found"] += (p["native"] or {}).get("relations", 0)
    cur = {}
    for a in n:
        d = {k: v / n[a] for k, v in acc[a].items()}
        if a == "rho-neg": cur[a] = {k: round(v, 4) for k, v in d.items()}; continue
        S0 = d["S0"]
        # relations-phase GAE is walk step adds + jump-table/restart/stride doubles and scalar mults + (counted) work
        step_adds = d["walk_steps"]  # one group addition per walk step
        rel_extra = d["gae:relations"] - step_adds
        comp = {"table build (oracle_setup adds)": d["gae:oracle_setup"], "walk step additions (1 per trial)": step_adds,
                "walk overhead: jump-table, restarts, stride, scalar mults (relations GAE - steps)": rel_extra,
                "factor base": d["gae:factor_base"], "linear algebra": d["gae:linear_algebra"], "final verify": d["gae:verify"]}
        cur[a] = {"S0": S0, "S0_components": comp, "S0_component_share": {k: v / S0 for k, v in comp.items()},
                  "check_sum_minus_S0": sum(comp.values()) - S0,
                  "U_priced_per_sqrt_r": d["U"], "U_by_counter": {k: v for k, v in d.items() if k.startswith("U:")},
                  "S_w": {str(w): S0 + w * d["U"] for w in (0, 0.1, 1)},
                  "unpriced_walk_mix_hashes_per_sqrt_r": d["walk_mix_hashes(unpriced)"], "relations_per_run": d["relations_found"], "runs": n[a]}
    out["curves"][str(b)] = cur
json.dump(out, open("breakdown.json", "w"), indent=1)
for b, cur in out["curves"].items():
    for a, v in cur.items():
        if a == "rho-neg": print(b, a, v.get("S0")); continue
        print(b, a, "S0=%.3f" % v["S0"], " ".join(f"[{k[:22]}]={s:.3f}" for k, s in v["S0_component_share"].items()), "U=%.3f chk=%.2g" % (v["U_priced_per_sqrt_r"], v["check_sum_minus_S0"]))
