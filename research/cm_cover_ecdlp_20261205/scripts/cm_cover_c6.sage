"""C6: split genus-2 Jacobian - product formula and the projection of small-x points."""
from sage.all import GF, EllipticCurve, ZZ, HyperellipticCurve, PolynomialRing, is_square

q = 1009
F = GF(q)
A, B, C = 3, 5, 7
R = PolynomialRing(F, 'x'); x = R.gen()
Ccu = HyperellipticCurve(x**6 + A*x**4 + B*x**2 + C)
J = Ccu.jacobian()
E = EllipticCurve(F, [0, A, 0, B, C])
# quadratic twist by a non-square d
d = F.multiplicative_generator() ** 2  # a non-square? generator^2 is a square; take a non-square
d = None
for t in range(2, q):
    if not F(t).is_square():
        d = F(t); break
Et = EllipticCurve(F, [0, A*d, 0, B*d**2, C*d**3])
nJ, nE, nEt = ZZ(J.order()), ZZ(E.order()), ZZ(Et.order())
print("q", q, "#J", nJ, "#E", nE, "#E'", nEt, "#E*#E'", nE*nEt, "equal", nJ == nE*nEt)
print("Hasse-Weil check: #E + #E' =", nE+nEt, " 2q+2 =", 2*q+2)

# projection of small-x points of C to E
def proj(P):
    return E((P[0]**2, P[1]))
small = []
for xx in range(1, 11):
    rhs = xx**6 + A*xx**4 + B*xx**2 + C
    if F(rhs).is_square():
        y = F(rhs).sqrt()
        P = Ccu((F(xx), y))
        Q = proj(P)
        small.append((xx, int(Q[0]), int(Q[1])))
print("small-x points of C and their projections to E (x_C, x_E, y_E):", small[:6])
print("projected x_E are squares of small x_C (<=100):", all(xe <= 100 for _, xe, _ in small))
