#!/usr/bin/env python3
"""Reading B for m=10 (and bars) per PRESET.txt. Inputs hard-coded from results.jsonl + parent analysis.json."""
import json
A1, A2 = 0.0941, 0.0363          # corrected floored bars (pkm_cost_rules_20261115, correct ML)
C1, C2 = 0.1893, 0.0658          # parent closure bars, reported only
# per-cell min over draws r0,r1; None = no finite bound
L = {10: 7, 11: 7, 12: 7, 13: 8, 14: 8, 15: 8}
U = {10: 7, 11: 7, 12: None, 13: None, 14: None, 15: None}
def ols(pts):
    n = len(pts); mx = sum(x for x, _ in pts) / n; my = sum(y for _, y in pts) / n
    return sum((x - mx) * (y - my) for x, y in pts) / sum((x - mx) ** 2 for x, _ in pts)
def sig_lo(rungs):
    mx = sum(rungs) / len(rungs)
    ys = [(N, U[N] if N < mx else L[N]) for N in rungs]
    return None if any(y is None for _, y in ys) else ols(ys)
def verdict(s):
    if s is None: return "INCONCLUSIVE"
    return "KILL" if s >= A1 else "not KILL by sigma_lo"
out = {}
prim = list(range(10, 16)); out["B_primary"] = {"rungs": prim, "sigma_lo": sig_lo(prim), "verdict": verdict(sig_lo(prim))}
rs = prim[:]
while True:  # B-sub: drop rungs whose required bound is missing, recompute mean, iterate
    mx = sum(rs) / len(rs)
    new = [N for N in rs if (U[N] if N < mx else L[N]) is not None]
    if new == rs: break
    rs = new
s = sig_lo(rs); ok = len(rs) >= 3 and max(rs) - min(rs) >= 5
out["B_sub"] = {"rungs": rs, "sigma_lo": s, "requirements_met": ok,
                "verdict": verdict(s) if ok else "INCONCLUSIVE",
                "vs_closure_bar": (s >= C1) if s is not None else None}
# primary as a function of the unknown U(12): KILL iff (8 - 0.5u)/17.5 >= A1
umax = max(u for u in range(7, 40) if (sum((N-12.5)*({10:7,11:7,12:u}.get(N, 8)) for N in prim)/17.5) >= A1)
out["B_primary_conditional"] = {"KILL_iff_U12_le": umax, "sigma_lo_if_U12_eq_8": (8-4)/17.5, "sigma_lo_if_U12_eq_7": (8-3.5)/17.5}
out["reading_A_m10"] = "INCONCLUSIVE: exact msolve D only at N=10,11 (2 rungs, span 1)"
out["bars"] = {"corrected": [A1, A2], "closure_reported": [C1, C2]}
out["implied_exponent_w1_at_sigma"] = {}
import math
H = lambda x: -x*math.log2(x)-(1-x)*math.log2(1-x)
for sg in (s,):
    d = 11 - 10*H(sg); out["implied_exponent_w1_at_sigma"][f"{sg:.4f}"] = (2/d if d > 0 else "inf")
print(json.dumps(out, indent=1))
