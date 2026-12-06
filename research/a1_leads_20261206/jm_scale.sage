"""Heuristic multivariate Coppersmith/JM probe on the m=3 Semaev polynomial.

Label: heuristic, no proof.  Goal: see whether a small lattice of shifts of
S_4(x,y,z,x_R) mod p, weighted by the box bound X, produces a polynomial that
vanishes at the known box solution when the univariate bound p^{1/4} is below L.
"""
from sage.all import GF, PolynomialRing, EllipticCurve, matrix, ZZ
from itertools import product
from random import Random

def run(p, L, deg=2):
    F = GF(p); A, B = -3, 1; E = EllipticCurve(F, [A, B])
    rng = Random(int(5))
    R = PolynomialRing(F, names=("X", "Y", "Z", "W", "T"))
    X, Y, Z, W, T = R.gens()
    S3 = ((X - Y)**2 * Z**2 - 2*((X + Y)*(X*Y + A) + 2*B)*Z + (X*Y - A)**2 - 4*B*(X + Y))
    S4 = S3(X=X, Y=Y, Z=T).resultant(S3(X=Z, Y=W, Z=T), T)
    FB = []
    for x in range(1, L+1):
        rhs = (x**3 + A*x + B) % p
        if rhs == 0: FB.append(E((x, 0)))
        elif pow(rhs, (p-1)//2, p) == 1:
            y = int(F(rhs).sqrt()); FB.append(E((x, y))); FB.append(E((x, p-y)))
    A1, A2, A3 = (FB[rng.randrange(len(FB))] for _ in range(3))
    Rp = A1 + A2 + A3
    x1, x2, x3, xR = int(A1[0]), int(A2[0]), int(A3[0]), int(Rp[0])
    # f(x,y,z) = S4(x,y,z,xR) mod p, centered
    Rz = PolynomialRing(F, names=("x", "y", "z"))
    xx, yy, zz = Rz.gens()
    f = R4 = None
    # substitute manually: build coefficients of S4 in X,Y,Z at W=xR
    S4x = S4(W=xR)
    # S4x is in F[X,Y,Z]; map to Rz by matching generators
    f = Rz(0)
    for mon, coef in S4x.dict().items():
        e = tuple(mon)  # (a,b,c,0,0)
        a, b, c = e[0], e[1], e[2]
        cval = int(coef)
        if cval > p//2: cval -= p
        f += cval * xx**a * yy**b * zz**c
    # lattice: for (a,b,c) in [0,deg]^3, rows x^a y^b z^c f and p * x^a... 
    mons = [t for t in product(range(deg+1), repeat=3)]
    # column monomials: degrees of f (<=4) shifted by deg
    cols = [t for t in product(range(deg+5), repeat=3)]
    cidx = {t: i for i, t in enumerate(cols)}
    rows = []
    for (a, b, c) in mons:
        row = [0]*len(cols)
        for mon, coef in f.dict().items():
            e = tuple(mon)
            tgt = (e[0]+a, e[1]+b, e[2]+c)
            if tgt in cidx:
                cv = int(coef)
                if cv > p//2: cv -= p
                row[cidx[tgt]] += cv * (L**(a+b+c))
        if any(row): rows.append(row)
    for (a, b, c) in mons:
        tgt = (a, b, c)
        if tgt in cidx:
            row = [0]*len(cols); row[cidx[tgt]] = p * (L**(a+b+c)); rows.append(row)
    M = matrix(ZZ, rows)
    print("p=%d L=%d rows=%d cols=%d" % (p, L, M.nrows(), M.ncols()), flush=True)
    Lr = M.LLL()
    hits = 0
    for i in range(min(20, Lr.nrows())):
        row = Lr[i]
        num = 0
        for (a, b, c) in cols:
            v = row[cidx[(a, b, c)]]
            if v: num += v * (x1**a) * (x2**b) * (x3**c)
        if num == 0: hits += 1
    print("short vectors vanishing at the box point:", hits, "of 20, box", (x1,x2,x3), flush=True)

run(65537, 40, deg=2)
run(65537, 40, deg=3)
run(65537, 5, deg=2)
