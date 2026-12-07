#!/usr/bin/env python3
"""Score the frozen predictions P1-P6 of PROTOCOL.md (amendment v5) from one verified payload.

Inputs: the off-worker verification directory (verification.json, comparison.json) and the
worker's analysis.json / posthoc.json. Integrity (I1-I4) must already have passed:
verification.json is required. Every prediction is reported PASS or FAIL with its measured
value; nothing here changes the frozen thresholds.
Usage: score_predictions.py VERIFICATION_DIR ARTIFACTS_DIR OUT.json
"""
import json, sys

ver_dir, art, out = sys.argv[1:4]
V = json.load(open(f"{ver_dir}/verification.json"))
assert V["payload_hashes_verified"] and V["analysis_rerun_byte_identical"] and V["rungs_and_commitments_equal_to_L0"]
C = json.load(open(f"{ver_dir}/comparison.json"))
A = json.load(open(f"{art}/analysis.json"))
P = json.load(open(f"{art}/posthoc.json"))
rung = {(r["rung"], r["negation"]): r for r in A["rungs"]}
ladder = sorted({r["rung"] for r in A["rungs"] if r["rung"].startswith("ladder")},
                key=lambda s: int("".join(ch for ch in s if ch.isdigit())))
top = ladder[-1]
overlap = lambda a, b: a[1] <= b[2] and b[1] <= a[2]
res = []

c4 = A["machine_ceiling_speedup"].get("4", A["machine_ceiling_speedup"].get(4))
res.append({"id": "P1", "claim": "scaling-probe ceiling at p=4 >= 3.28 (L0)", "value": c4, "pass": c4 >= 3.28})

vals = {neg: rung[("ledger-n877", neg)]["m4"]["speedup_vs_inproc"] for neg in (False, True)}
res.append({"id": "P2", "claim": "n=877: m=4 speedup vs inproc < 1, plain and negation",
            "value": vals, "pass": all(v[0] < 1 for v in vals.values())})

aa = {r: rung[(r, False)]["AA_proc1b_over_proc1a"] for r in ladder if r != ladder[0]}
res.append({"id": "P3", "claim": "A/A gm CI inside [0.95, 1.05] at 36 and 40 bits", "value": aa,
            "pass": all(v[1] is not None and v[1] >= 0.95 and v[2] <= 1.05 for v in aa.values())})

ph = {r["rung"]: r for r in P["rungs"]}[top]["m4"]["work_normalised_speedup_m_B_P"]
l0_ph = C["posthoc_work_normalised"][top]["L0"]["m4"]
res.append({"id": "P4", "claim": f"{top}: work-normalised S4 in [3.0, 4.0] and CI overlaps L0 {l0_ph}",
            "value": ph, "pass": 3.0 <= ph[0] <= 4.0 and overlap(ph, l0_ph)})

cmp_top = {r["rung"]: r for r in C["rungs"] if not r["negation"]}[top]
s4, l0_s4 = cmp_top["isolab"]["m4"]["speedup_vs_proc1"], cmp_top["L0"]["m4"]["speedup_vs_proc1"]
res.append({"id": "P5", "claim": f"{top}: raw S4 CI overlaps L0 {l0_s4}", "value": s4, "pass": overlap(s4, l0_s4)})

mop = [rung[(r, False)]["m4"]["measured_over_predicted"][0] for r in ladder]
res.append({"id": "P6", "claim": "m=4 measured/proxy increases with ladder size", "value": dict(zip(ladder, mop)),
            "pass": all(a < b for a, b in zip(mop, mop[1:]))})

json.dump({"schema": "p192.dp-wall-predictions/v1", "protocol": "amendment v5 (frozen 2026-12-04)",
           "predictions": res, "passed": sum(r["pass"] for r in res), "of": len(res)}, open(out, "w"), indent=1)
for r in res:
    print(f"{r['id']} {'PASS' if r['pass'] else 'FAIL'}  {r['claim']}: {r['value']}")
