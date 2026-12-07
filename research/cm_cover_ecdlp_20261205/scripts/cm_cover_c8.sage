"""C8: x-only (Kummer) pair bookkeeping for the genus-2 cover; same count as C7."""
from sage.all import GF, ZZ, HyperellipticCurve, PolynomialRing

q = 1009
F = GF(q)
R = PolynomialRing(F, 'x'); x = R.gen()
f = x**6 + 3*x**4 + 5*x**2 + 7
C = HyperellipticCurve(f)
nJ = ZZ(C.jacobian().order())

# x-only: count unordered pairs {x1,x2} with xi in [1,B] and f(xi) a square (or zero)
def xs(B):
    out = []
    for xx in range(1, B+1):
        r = f(F(xx))
        if r == 0 or r.is_square():
            out.append(xx)
    return out

for B in (32, 45):
    X = xs(B)
    pairs = len(X)*(len(X)+1)//2
    print("B", B, "#x with points", len(X), "x-only pairs", pairs,
          "m=2 density", round(pairs*pairs/nJ, 4), "cost ~", pairs)

# Semaev-style bookkeeping: m=2 decomposition in J_C has 4 x-variables (two per divisor),
# the Mumford group law gives degree ~2 per variable; the E case has 2 variables, degree 2.
print("bookkeeping: J_C m=2 system = 4 variables deg 2; E m=2 system = 2 variables deg 2; solution count ~ B^4/q^2 = 1 at density one")
