"""C9: the CM automorphism of y^2=x^5+1 acts as a scalar on a prime-order subgroup of J."""
from sage.all import GF, ZZ, HyperellipticCurve, PolynomialRing, factor

q = 1021
F = GF(q)
R = PolynomialRing(F, 'x'); x = R.gen()
C = HyperellipticCurve(x**5 + 1)
J = C.jacobian()
nJ = ZZ(J.order())
fac = factor(nJ)
print("q", q, "#J", nJ, "factor", fac)
r = max(p for p, e in fac)          # 71
cof = nJ // r
zeta = F.multiplicative_generator() ** ((q - 1) // 5)
assert zeta**5 == 1 and zeta != 1

def phi_pt(P):
    return C((zeta * P[0], P[1]))

for _ in range(20):
    P = C.random_point()
    D = J(P) * cof
    if D == J(0):
        continue
    Dp = J(phi_pt(P)) * cof
    if Dp == J(0):
        continue
    # brute force lambda in [0, r)
    cur = J(0); lam = None
    for k in range(r):
        if cur == Dp:
            lam = k; break
        cur = cur + D
    print("r", r, "lambda", lam, "lambda^5 mod r", (lam**5) % r if lam is not None else None,
          "on-curve check", C(phi_pt(P)) is not None)
    break
