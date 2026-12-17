#!/usr/bin/env python3
"""Stage-(a) final report: all nine toy sphere sums vs the direct F_47
oracle, concrete e_0 / K / deg-G bounds per query (gate-expanded form of
eq. (3.9)), and the merged verify_a results for the answer sum.

Inputs:  sphere_results.json  (written by run_sphere.py at the end)
         verify_a_report.json (written by verify_a.py)
Output:  stage_a_report.json
"""
import json

from family import Family
from f47direct import Curve, WeightOracle, build_chain
from s5core import pdeg

p = 47
CHAIN = build_chain(49, 3, 1)
GAPS = [CHAIN[j + 1] - CHAIN[j] for j in range(len(CHAIN) - 1)]
fam = Family(p, (0, 0, 0, 1, 8), [(0, 14), (25, 17)], (2, 3))
c47 = Curve(p, [0, 0, 0, 1, 8])
orc = WeightOracle(c47, [(0, 14), (25, 17)], CHAIN, 2)

sphere_results = json.load(open("sphere_results.json"))
verify_a = json.load(open("verify_a_report.json"))

s, Y = fam.s, 10                       # toy: B = A_rad^2+1 = 10, Y = B^g
deg_d = pdeg(fam.D)


def census(points):
    h0 = h1 = h_w = h_c = sb2 = 0
    e = [1, 0]
    for v in points:
        for j in range(len(CHAIN) - 1):
            h1 += 1
            h_c = max(h_c, sum(abs(a) for a in v))
            sb2 += GAPS[j] ** 2
            idx = [v[k] * (CHAIN[j + 1] + CHAIN[j]) + 2 * e[k]
                   for k in range(s)]
            h0 += 1
            h_w = max(h_w, sum(abs(a) for a in idx))
            for h in range(len(CHAIN)):
                if h != j and h != j + 1:
                    idx2 = [v[k] * CHAIN[h] + e[k] for k in range(s)]
                    h0 += 2
                    h_w = max(h_w, sum(abs(a) for a in idx2))
    return h0, h_w, h1, h_c, sb2


def sphere_points(c, j):
    pts = []
    r = int(round(j ** 0.5))
    while (r + 1) ** 2 <= j:
        r += 1
    while r * r > j:
        r -= 1
    for x in range(-r, r + 1):
        if x * x == j:
            pts.append((c + x, -1))
    return pts


report = {"deg_D": deg_d, "sums": {}}
all_ok = True
for C in (0, 3, 6):
    for J in (0, 1, 2):
        key = "%d_%d" % (C, J)
        sr = sphere_results[key]
        pts = sphere_points(C, J)
        h0, h_w, h1, h_c, sb2 = census(pts)
        e0 = h0 * h_w ** 2 + (h_c + 2) ** 2 * sb2
        K = max(4 * Y * Y, 128 * s * s * (e0 + 1))
        m = sr["m"]
        deg_n = max(sr["deg_N"])
        deg_g = deg_d * max(e0 - m, 0) + max(deg_n, 0)
        checks = {
            "direct_matches": sr["match"],
            "oracle_agrees": sr["family_at_1"] == sr["direct"],
            "m_le_e0": m <= e0,
            "deg_G_le_K": deg_g <= K,
        }
        ok = all(checks.values())
        all_ok &= ok
        report["sums"][key] = {
            "direct": sr["direct"], "family_at_1": sr["family_at_1"],
            "m": m, "deg_N": deg_n,
            "sphere_points": pts,
            "h0": h0, "H_W": h_w, "h1": h1, "H_C": h_c, "sum_b2": sb2,
            "e0": e0, "K": K, "deg_G_upper_bound": deg_g,
            "checks": checks, "ok": ok,
        }
        print("%s direct=%d family=%d m=%d e0=%d K=%d degG<=%d  %s"
              % (key, sr["direct"], sr["family_at_1"], m, e0, K, deg_g,
                 "OK" if ok else "FAIL %s" % checks), flush=True)

# answer-sum extras from verify_a
report["answer_sum"] = verify_a
report["answer_checks"] = verify_a["checks"]
all_ok &= all(verify_a["checks"].values())

report["all_ok"] = all_ok
with open("stage_a_report.json", "w") as f:
    json.dump(report, f, indent=1)
print("STAGE (a) ALL OK" if all_ok else "STAGE (a) FAILURES PRESENT")