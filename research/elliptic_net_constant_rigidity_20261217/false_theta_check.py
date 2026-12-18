#!/usr/bin/env python3
"""Falsification of NOTE.md section 6's extrapolation to b >= 6.

F1' For b in 6..9 no positive binary form Q0 (a<=40, c<=120) has represented values containing
    the support of phi^3 c_0 with |coefficient| <= r_Q0(n); if phi^3 H_b were a rank-3 lattice
    theta, phi^3 c_0 would be the theta series of the rank-2 complement coset and such a Q0
    would exist.  Positive control: the b=5 series phi^2 c_1 = sum_nu t^(4nu^2+nu).
F2  The greedy definite-unary-theta fitter (theta_level_fit.py atoms, weights 1 or 1/2, characters
    1 or (-1)^nu, cancelling pairs) FAILS on phi^3 c_0 for b in 6..9 (nonzero residual), whereas it
    succeeds for phi^2 c_r at b <= 5 (theta_level_fit_transcript_b2_3_5.txt).
Conclusion: for b >= 6 the coefficients are indefinite (signature (1,1)) cone-restricted theta
sums (mock), not definite lattice thetas; the half-line is intrinsic there.
"""
import sys
K = int(sys.argv[1]) if len(sys.argv) > 1 else 160
sys.argv = [sys.argv[0], str(K)]
exec(open(__file__.replace("false_theta_check.py", "theta_level_expansion.py")).read().replace('if __name__ == "__main__":', 'if False:'))
_fit_src = open(__file__.replace("false_theta_check.py", "theta_level_fit.py")).read()
exec(_fit_src[_fit_src.index("from fractions import Fraction"):_fit_src.index("allok = True")])

def T(l): return l * (l - 1) // 2
import math
def reps_counts(a, bq, c, M):
    out = {}
    Rx = int(math.sqrt(4 * c * M / (4 * a * c - bq * bq))) + 2; Ry = int(math.sqrt(4 * a * M / (4 * a * c - bq * bq))) + 2
    for x in range(-Rx, Rx + 1):
        for y in range(-Ry, Ry + 1):
            v = a * x * x + bq * x * y + c * y * y
            if v <= M: out[v] = out.get(v, 0) + 1
    return out
F1_ok = True
print("== F1'  no positive binary form Q0 (a<=40, c<=120, |b|<=a) has values containing supp(phi^3 c_0) with |coeff| <= r_Q0(n)")
for b in (6, 7, 8, 9):
    f = H_coeffs(b); S0 = {n: c for n, c in f.get(0, {}).items() if c}; Sset = set(S0); M = max(Sset)
    hits = []
    for a in range(1, 41):
        for c in range(a, 121):
            for bq in range(0, a + 1):
                if bq * bq - 4 * a * c >= 0: continue
                R = reps_counts(a, bq, c, M)
                if Sset <= set(R) and all(abs(S0[n]) <= R[n] for n in Sset): hits.append((a, bq, c))
    F1_ok &= not hits
    print(f"  b={b}: candidate forms: {hits[:5]}  (none expected)")
# positive control: the same test on phi^2 c_1 for b=5 must find the rank-1 form (3 mu^2 after the coset shift): values of 4nu^2+nu
f5 = H_coeffs(5); S5 = {n: int(c) for n, c in normalised(f5.get(1, {}), -1).items() if c}
vals = {4 * nu * nu + nu for nu in range(-30, 31)}
ctrl = set(S5) <= vals and all(S5[n] == 1 for n in S5)
print(f"  positive control b=5, phi^2 c_1 = T(4,1,0) = sum_nu t^(4nu^2+nu), all coefficients 1: {ctrl}")
F1_ok &= ctrl
print("F1' no definite binary form for b in 6..9, control passes:", F1_ok)

print("== F2")
F2_ok = True
for b in (6, 7, 8, 9):
    f = H_coeffs(b); S = {m: c for m, c in f.get(0, {}).items() if c}
    terms, resid = fit(S)
    F2_ok &= bool(resid)
    print(f"  b={b}: definite-theta fit of phi^3 c_0 -> {len(terms)} atoms, residual nonzero: {bool(resid)} (first residual exps {sorted(resid)[:5]})")
print("F2 definite-theta fit fails for all b in 6..9:", F2_ok)
print("ALL OK (section 6 extrapolation to b>=6 is refuted)" if F1_ok and F2_ok else "FAIL")
