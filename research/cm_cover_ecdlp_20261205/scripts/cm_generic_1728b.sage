"""C3 (prime-order subgroup): j=1728, phi(x,y)=(-x, i y) acts as a scalar on <P>."""
from sage.all import GF, EllipticCurve, ZZ, discrete_log, factor

p = 10069
F = GF(p)
i = F.multiplicative_generator() ** ((p - 1) // 4)
assert i * i == -1
a = 199
E = EllipticCurve(GF(p), [a, 0])
n = ZZ(E.order())
fac = factor(n)
print("n", n, "factor", fac)
r = max(q for q, e in fac if q > 10)  # a large prime factor
cof = n // r
P = E.random_point() * cof
assert P.order() == r
def phi(P):
    return E((-P[0], i * P[1]))
lam = discrete_log(phi(P), P, operation='+')
print("r", r, "lambda", lam, "check", lam * P == phi(P), "lambda^2+1 mod r", (lam**2 + 1) % r)
# second generator
P2 = E.random_point() * cof
lam2 = discrete_log(phi(P2), P2, operation='+')
print("second point lambda", lam2, "same scalar:", lam == lam2)
