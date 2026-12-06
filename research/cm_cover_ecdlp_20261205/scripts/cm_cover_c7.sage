"""C7: Mumford (small-x pair) factor bases for genus 2 vs the E case."""
from sage.all import GF, ZZ, HyperellipticCurve, EllipticCurve, PolynomialRing

q = 1009
F = GF(q)
R = PolynomialRing(F, 'x'); x = R.gen()
# a smooth genus-2 curve
f = x**6 + 3*x**4 + 5*x**2 + 7   # smooth? check
C = HyperellipticCurve(f)
J = C.jacobian()
nJ = ZZ(J.order())
print("q", q, "#J", nJ, "q^2", q*q)

def count_points(B):
    pts = []
    for xx in range(1, B+1):
        rhs = f(F(xx))
        if rhs == 0:
            pts.append((F(xx), F(0)))
        elif rhs.is_square():
            y = rhs.sqrt()
            pts.append((F(xx), y)); pts.append((F(xx), -y))
    return pts

for B in (16, 24, 32, 45):
    pts = count_points(B)
    npairs = len(pts)*(len(pts)+1)//2
    dens2 = float(ZZ(npairs)**2 / nJ) if False else float(npairs*npairs/nJ)
    print("B", B, "#points", len(pts), "#pairs", npairs, "density m=2", round(dens2,4),
          "cost m=2 = #pairs ~", npairs, " (rho ~", float(2*q**0.5), ")")

# E case for comparison
E = EllipticCurve(F, [0,3,0,5,7])
nE = ZZ(E.order())
B = 32
cnt = 0
for xx in range(1, B+1):
    rhs = xx**3 + 3*xx**2 + 5*xx + 7
    if F(rhs).is_square():
        cnt += 2
print("E: B", B, "#points", cnt, "density B^2/#E", round(cnt*cnt/nE,4), "cost B", B, "rho", float(2*q**0.5))
