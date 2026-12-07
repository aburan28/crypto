"""C4 (supersingular) and C5 (genus-2 cover count) numerical checks."""
from sage.all import GF, EllipticCurve, ZZ, HyperellipticCurve, PolynomialRing

p = 10069
found = None
for a in range(0, 50):
    for b in range(1, 50):
        if (4*a**3 + 27*b**2) % p == 0:
            continue
        E = EllipticCurve(GF(p), [a, b])
        if ZZ(E.order()) == p + 1:
            found = (a, b); break
    if found: break
a4, b4 = found
E4 = EllipticCurve(GF(p), [a4, b4])
G = E4.abelian_group()
print("C4 supersingular: p", p, "a,b", (a4, b4), "#E", ZZ(E4.order()), "group", G, "cyclic", G.is_cyclic())

q = 1009
R = PolynomialRing(GF(q), 'x'); x = R.gen()
A, B, Cc = 3, 5, 7   # f(u) = u^3 + A u^2 + B u + C, C != 0
f = x**6 + A*x**4 + B*x**2 + Cc
C = HyperellipticCurve(f)
J = C.jacobian()
order = ZZ(J.order())
E = ElliptipticCurve = None
from sage.all import EllipticCurve as EC
Eu = EC(GF(q), [0, A, 0, B, Cc])  # y^2 = u^3 + A u^2 + B u + C
print("C5 cover: q", q, "#J", order, "q^2", q*q, "ratio", float(order/q**2), "#E", ZZ(Eu.order()))
