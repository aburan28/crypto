"""§4 check: univariate Coppersmith on the Semaev cubic in x3.

For p = 1009 (threshold p^{1/4} = 5.63) with L = 10 the density-one box is
above the bound; for p = 65537 (threshold 16.0) the same L = 10 is below it.
small_roots is Sage's Coppersmith implementation.
"""
from sage.all import GF, PolynomialRing, EllipticCurve
from random import Random

def run(p, L, tries=5):
    F = GF(p); A, B = -3, 1
    E = EllipticCurve(F, [A, B])
    rng = Random(int(11))
    R = PolynomialRing(F, names=("X1", "X2", "X3", "X4", "Z"))
    X1, X2, X3, X4, Z = R.gens()
    S3 = ((X1 - X2)**2 * X3**2 - 2*((X1 + X2)*(X1*X2 + A) + 2*B)*X3
          + (X1*X2 - A)**2 - 4*B*(X1 + X2))
    S4 = S3(X1=X1, X2=X2, X3=Z).resultant(S3(X1=X3, X2=X4, X3=Z), Z)
    FB = []
    for x in range(1, L+1):
        rhs = (x**3 + A*x + B) % p
        if rhs == 0: FB.append(E((x, 0)))
        elif pow(rhs, (p-1)//2, p) == 1:
            y = int(F(rhs).sqrt()); FB.append(E((x, y))); FB.append(E((x, p-y)))
    found = 0; total = 0
    for _ in range(tries):
        A1, A2, A3 = (FB[rng.randrange(len(FB))] for _ in range(3))
        Rp = A1 + A2 + A3
        if Rp.is_zero(): continue
        x1, x2, x3, xR = int(A1[0]), int(A2[0]), int(A3[0]), int(Rp[0])
        Rz = PolynomialRing(F, "t"); t = Rz.gen()
        vals = [S4(X1=x1, X2=x2, X3=c, X4=xR) for c in range(5)]
        f = Rz.lagrange_polynomial(list(zip(range(5), vals)))
        total += 1
        roots = f.monic().small_roots(X=L, beta=1.0, epsilon=0.05)
        if x3 in [int(r) for r in roots]: found += 1
    print("p=%d L=%d  p^{1/4}=%.2f  recovered %d/%d" % (p, L, float(p)**0.25, found, total), flush=True)

run(1009, 10)     # above the bound (10 > 5.63)
run(1009, 4)      # below (4 < 5.63)
run(1009, 3)      # well below
run(65537, 10)    # below (10 < 16.0)
