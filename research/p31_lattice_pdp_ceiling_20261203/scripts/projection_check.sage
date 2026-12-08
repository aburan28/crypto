"""
Direct check of the determinant identity used in REPORT.md section 2.

For the shift family  x^a f^j p^(t-j),  a in {0..3}^3, 0 <= j <= t, the
projection onto the leading monomials a + j*(4,4,4) is triangular with
diagonal p^(t-j) * X^|a+j*(4,4,4)|.  This script builds that projection
matrix exactly and compares its determinant with the closed form.
"""
import json
import sys

from sage.all import PolynomialRing, ZZ, matrix

P = 2**31 - 1
B = 1536
R5 = PolynomialRing(ZZ, names=("x1", "x2", "x3", "x4", "xv"))
g1, g2, g3, g4, Xv = R5.gens()
S3 = (g1 - g2) ** 2 * Xv**2 - 2 * ((g1 + g2) * (g1 * g2 - 3) + 42) * Xv \
     + (g1 * g2 + 3) ** 2 - 84 * (g1 + g2)
S4 = S3.resultant(S3.subs({g1: g3, g2: g4}), Xv)
R4 = PolynomialRing(ZZ, names=("x1", "x2", "x3", "x4"))
R3 = PolynomialRing(ZZ, names=("x1", "x2", "x3"))
x1, x2, x3 = R3.gens()
f = R3(R4(S4).subs({R4.gens()[3]: 12345}))

ALPHA = [(a, b, c) for a in range(4) for b in range(4) for c in range(4)]
lm = tuple(f.lm().exponents()[0])
assert lm == (4, 4, 4), lm


def run(t, X=B):
    rows = []
    for j in range(t + 1):
        fj = f ** j
        for a in ALPHA:
            rows.append((a, j, x1**a[0] * x2**a[1] * x3**a[2] * fj))
    leads = []
    for a, j, _ in rows:
        leads.append((a[0] + j * lm[0], a[1] + j * lm[1], a[2] + j * lm[2]))
    assert len(set(leads)) == len(leads), "leading monomials collide"
    idx = {m: i for i, m in enumerate(leads)}
    N = len(rows)
    M = matrix(ZZ, N, N)
    for r, (a, j, poly) in enumerate(rows):
        for m, c in poly.dict().items():
            if tuple(m) in idx:
                col = idx[tuple(m)]
                M[r, col] = int(c) * P ** (t - j) * X ** sum(m)
    det_direct = int(M.det())
    det_formula = 1
    for a, j, _ in rows:
        det_formula *= P ** (t - j) * X ** (sum(a) + j * sum(lm))
    ok = det_direct == det_formula
    return {"t": t, "N": N, "det_equal": ok,
            "det_bits": abs(det_direct).bit_length(),
            "formula_bits": abs(det_formula).bit_length()}


if __name__ == "__main__":
    out = [run(t) for t in (1, 2)]
    print(json.dumps(out, indent=2, default=int))
    assert all(r["det_equal"] for r in out)
