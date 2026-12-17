#!/usr/bin/env python3
"""Stage-(a) final checks on the answer sphere sum (C=3, J=1).

Recomputes the answer sum over the F_47[S] family (the sphere job only
records m/deg/at_1 in sphere_results.json, not the numerator N), then:

  1. census of the eq. (3.9) gate factors (45 W / 5 C per summand)
     -> concrete e_0 = h_0 H_W^2 + (H_C+2)^2 sum b_nu^2   (tate.tex:23)
  2. m_sum <= e_0  (D^e_0 clears the sum; Lemma net + eq:quotientdegree)
  3. deg G <= K = max(4 Y^2, 128 s^2 (e_0+1))            (tate.tex:32)
     via deg G <= deg(D^(e_0-m) N) = 9 (e_0-m) + deg N
  4. G(1)/D(1)^e_0 == answer, i.e. at_one(Sigma) == 34
  5. branch interpolation identity (tate.tex eq:branch) coefficientwise
     at prec 256 and 512 on the real (N, m).

Writes verify_a_report.json.
"""
import json
import time

from family import Family
from f47direct import Curve, WeightOracle, build_chain
from s5core import pdeg
from tate_series import branch_interp_check

p = 47
CHAIN = build_chain(49, 3, 1)          # [0, 1, 4, 13, 22, 49]
GAPS = [CHAIN[j + 1] - CHAIN[j] for j in range(len(CHAIN) - 1)]

fam = Family(p, (0, 0, 0, 1, 8), [(0, 14), (25, 17)], (2, 3))
c47 = Curve(p, [0, 0, 0, 1, 8])
orc = WeightOracle(c47, [(0, 14), (25, 17)], CHAIN, 2)

# ---------------------------------------------------------- gate census
def census(points):
    """Concrete h_0, H_W, h_1, H_C, sum b^2 for the gate-expanded form
    of eq. (3.9) over the given sphere points v = (c, -1)."""
    h0 = 0
    h_w = 0
    h1 = 0
    h_c = 0
    sb2 = 0
    e = [1, 0]
    for v in points:
        c = v[0]
        for j in range(len(CHAIN) - 1):
            # one C_{b_j, v} and one main W per gap
            h1 += 1
            h_c = max(h_c, sum(abs(a) for a in v))
            sb2 += GAPS[j] ** 2
            idx = [v[k] * (CHAIN[j + 1] + CHAIN[j]) + 2 * e[k]
                   for k in range(fam.s)]
            h0 += 1
            h_w = max(h_w, sum(abs(a) for a in idx))
            for h in range(len(CHAIN)):
                if h != j and h != j + 1:
                    idx2 = [v[k] * CHAIN[h] + e[k] for k in range(fam.s)]
                    h0 += 2                      # W^2 counts twice
                    h_w = max(h_w, sum(abs(a) for a in idx2))
    return h0, h_w, h1, h_c, sb2


def sphere_points(c, j):
    """k_0=1 sphere points (c+x, -1) with x^2 = j, x integral."""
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


# ------------------------------------------------------- recompute answer
t0 = time.time()
print("recomputing C=3 J=1 sphere sum ...", flush=True)
Sigma = fam.sphere_sum(3, 1, 1, 3, CHAIN)
N, m = Sigma
t1 = time.time()
print("done in %.0fs  m=%d  degN=%s" % (t1 - t0, m, [pdeg(x) for x in N]),
      flush=True)

deg_n = max(pdeg(x) for x in N)
deg_d = pdeg(fam.D)
ans_dir = orc.sphere_sum(3, 1, 1, 3)
ans_fam = fam.at_one(Sigma)

pts = sphere_points(3, 1)
h0, h_w, h1, h_c, sb2 = census(pts)
e0 = h0 * h_w ** 2 + (h_c + 2) ** 2 * sb2
s, Y = fam.s, 10                      # toy: s=2, B=A_rad^2+1=10, Y=B^g=10
K = max(4 * Y * Y, 128 * s * s * (e0 + 1))
deg_g_bound = deg_d * (e0 - m) + deg_n

rep = {
    "answer_direct": ans_dir,
    "answer_family": ans_fam,
    "m": m,
    "deg_N": deg_n,
    "deg_D": deg_d,
    "sphere_points": pts,
    "h0": h0, "H_W": h_w, "h1": h1, "H_C": h_c, "sum_b2": sb2,
    "e0": e0,
    "K": K,
    "deg_G_upper_bound": deg_g_bound,
    "checks": {
        "at_one_matches": ans_fam == ans_dir,
        "m_le_e0": m <= e0,
        "deg_G_le_K": deg_g_bound <= K,
    },
}
print(json.dumps(rep, indent=1), flush=True)

# ------------------------------------------- branch interpolation checks
for prec in (256, 512):
    t0 = time.time()
    branch_interp_check(fam, Sigma, prec=prec)
    rep["checks"]["interp_%d" % prec] = True
    print("interpolation identity OK at prec=%d (%.0fs)"
          % (prec, time.time() - t0), flush=True)

with open("verify_a_report.json", "w") as f:
    json.dump(rep, f, indent=1)
print("ALL CHECKS PASSED" if all(rep["checks"].values())
      else "FAILURE: %s" % rep["checks"], flush=True)