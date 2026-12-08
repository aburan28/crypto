"""
Exact shape of the Semaev polynomials for the benchmark curve
y^2 = x^3 - 3x + 21, and of the trivariate form used by the lattice.

Prints:
  - S_3, S_4 degree and monomial data (four variables);
  - for several x_R, the shape of f = S_4(x1,x2,x, x_R):
    total degree, support size, grevlex leading monomial and its coefficient.
"""
from sage.all import PolynomialRing, ZZ

A0, B0 = -3, 21
R5 = PolynomialRing(ZZ, names=("x1", "x2", "x3", "x4", "xv"))
g1, g2, g3, g4, Xv = R5.gens()
S3 = (g1 - g2) ** 2 * Xv**2 - 2 * ((g1 + g2) * (g1 * g2 + A0) + 2 * B0) * Xv \
     + (g1 * g2 - A0) ** 2 - 4 * B0 * (g1 + g2)
S4 = S3.resultant(S3.subs({g1: g3, g2: g4}), Xv)
print("S3 degree in X:", S3.degree(Xv), " total degree:", S3.total_degree())
print("S4 total degree:", S4.total_degree())
print("S4 degree in each var:", [S4.degree(v) for v in (g1, g2, g3, g4)])
print("S4 #monomials (4 vars):", len(S4.dict()))
print("S4 max |coeff| bits:", max(abs(int(c)).bit_length() for c in S4.coefficients()))

R4 = PolynomialRing(ZZ, names=("x1", "x2", "x3", "x4"))
R3 = PolynomialRing(ZZ, names=("x1", "x2", "x3"))
x1, x2, x3 = R3.gens()
for xr in (12345, 987654321, 2147483000):
    f = R3(R4(S4).subs({R4.gens()[3]: xr}))
    supp = [tuple(m) for m in f.dict()]
    lm = tuple(f.lm().exponents()[0])
    print("xR=%d: total degree %d, support %d, lm %s, |lm|_1 %d, lc %s"
          % (xr, f.total_degree(), len(supp), lm, sum(lm), f.lc()))
