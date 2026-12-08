"""
Attack 3 check: factor bases defined by sparse high-degree polynomials.

If F = {x : f(x) = 0} with deg f = L, the decomposition system is
  S_4(x1,x2,x3;xR) = 0,  f(x2) = 0,  f(x3) = 0.
Eliminating x2 and x3 by resultants gives a univariate polynomial in x1 whose
degree governs the cost.  This script measures that degree for f = x^L - 1,
the subgroup case, for small L.
"""
import json
import sys
from sage.all import PolynomialRing, ZZ, QQ

R5 = PolynomialRing(ZZ, names=("x1", "x2", "x3", "x4", "xv"))
g1, g2, g3, g4, Xv = R5.gens()
A0, B0 = -3, 21
S3 = (g1 - g2) ** 2 * Xv**2 - 2 * ((g1 + g2) * (g1 * g2 + A0) + 2 * B0) * Xv \
     + (g1 * g2 - A0) ** 2 - 4 * B0 * (g1 + g2)
S4 = S3.resultant(S3.subs({g1: g3, g2: g4}), Xv)
R4 = PolynomialRing(ZZ, names=("x1", "x2", "x3", "x4"))
R3 = PolynomialRing(QQ, names=("x1", "x2", "x3"))
x1, x2, x3 = R3.gens()
S = R3(R4(S4).subs({R4.gens()[3]: 12345}))

out = []
for L in (2, 3, 4, 5, 6):
    f = x2 ** L - 1
    r1 = S.resultant(f, x2)              # polynomial in x1, x3
    d3 = r1.degree(x3) if r1 != 0 else 0
    f3 = x3 ** L - 1
    r2 = r1.resultant(f3, x3) if r1 != 0 else 0
    d1 = r2.degree(x1) if r2 != 0 else 0
    out.append({"L": L, "deg_x3_after_x2": int(d3),
                "deg_x1_after_both": int(d1), "L^2": L * L})
    print(json.dumps(out[-1], default=int), flush=True)
