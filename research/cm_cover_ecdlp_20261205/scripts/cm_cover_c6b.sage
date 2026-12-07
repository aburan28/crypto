"""C6: the second factor of the split Jacobian is the quartic's Jacobian."""
from sage.all import GF, ZZ, HyperellipticCurve, EllipticCurve, PolynomialRing
q = 1009
F = GF(q)
R = PolynomialRing(F, 'X'); X = R.gen()
f = X**3 + 3*X**2 + 5*X + 7
E1 = EllipticCurve(F, [0,3,0,5,7])
J1 = HyperellipticCurve(X**6 + 3*X**4 + 5*X**2 + 7).jacobian()
# quotient by sigma*iota: Y^2 = X*f(X) (quartic, genus 1)
H2 = HyperellipticCurve(X*f(X))
print("quartic genus:", H2.genus())
try:
    J2 = H2.jacobian()
    n2 = ZZ(J2.order())
except Exception as e:
    n2 = None
    print("quartic jacobian failed:", e)
# alternative: point count on the quartic + infinity
cnt = 1
for xx in F:
    if (xx*f(xx)).is_square():
        cnt += 1 if xx*f(xx) != 0 else 1
print("#quartic points (approx):", cnt)
nJ, nE1 = ZZ(J1.order()), ZZ(E1.order())
print("#J", nJ, "#E1", nE1, "quotient", nJ//nE1, "exact division", nJ % nE1 == 0)
print("Hasse for 961: |961-(q+1)| =", abs(961-(q+1)), " 2sqrt(q) =", float(2*q**0.5))
