# Zero test: univariate X1-slice at the parameters of a genuine F_p decomposition.
import itertools, time, random
p = 2147483629
F = GF(p)
K.<w> = GF(p**6)
a0 = F(1)
s = F(3).sqrt(); i = F(-1).sqrt()
E = EllipticCurve(K, [0, 1, 0, 2*K(a0), K(a0)**2])
EF = EllipticCurve(F, [0, 1, 0, 2*a0, a0**2])
Rx.<x> = PolynomialRing(K)
R.<X> = PolynomialRing(F)
D = 81

def phi(P):
    if P.is_zero(): return K(-1)
    x, y = P[0], P[1]
    den = -s*y + i*(x + 3*a0)
    return None if den == 0 else (s*y + i*(x + 3*a0))/den

def phiF(P):
    x, y = F(P[0]), F(P[1])
    return (s*y + i*(x + 3*a0))/(-s*y + i*(x + 3*a0))

def preimages(a):
    a = K(a)
    if a == 1 or a == -1: return None
    c = i*(a - 1)/(s*(a + 1))
    cub = (c*(x + 3*a0))**2 - (x**3 + x**2 + 2*a0*x + a0**2)
    rr = cub.roots()
    return [E(r, c*(r + 3*a0)) for r, m in rr] if len(rr) == 3 else None

def row_values(b, xvals, P3L, P4L, a5):
    pre2 = preimages(b)
    out = []
    for xv in xvals:
        pre1 = preimages(xv)
        if pre1 is None: out.append(None); continue
        S12 = [P1+P2 for P1 in pre1 for P2 in pre2]
        S34 = [P3+P4 for P3 in P3L for P4 in P4L]
        prod = K(1); ok = True
        for A in S12:
            for B in S34:
                z = phi(-(A+B))
                if z is None: ok = False; break
                prod *= (K(a5)-z)
            if not ok: break
        out.append(prod if ok else None)
    return out

def ratinterp(xs, ys):
    A = []; rhs = []
    for xi, yi in zip(xs, ys):
        A.append([xi**k for k in range(D+1)] + [-yi*xi**k for k in range(D)])
        rhs.append(yi*xi**D)
    A = Matrix(F, A); rhs = vector(F, rhs)
    for _ in range(60):
        sel = random.sample(range(len(xs)), 2*D+1)
        As = A[sel, :]
        if As.rank() == 2*D+1:
            sol = As.solve_right(vector(F, [rhs[t] for t in sel]))
            if A*sol == rhs:
                return list(sol[:D+1]), list(sol[D+1:]) + [F(1)]
    return None

def rndF():
    while True:
        P = EF.random_point()
        if not P.is_zero() and P[1] != 0: return P

xs = [F(k) for k in range(1, 230)]
tests = 0; zeros = 0
for trial in range(2):
    while True:
        P1r, P2r, P3r, P4r = rndF(), rndF(), rndF(), rndF()
        P5r = -(P1r+P2r+P3r+P4r)
        if P5r.is_zero() or P5r[1] == 0: continue
        aa = [phiF(Q) for Q in (P1r,P2r,P3r,P4r,P5r)]
        if 0 in aa: continue
        break
    print("decomposition a =", aa, " sum check:", P1r+P2r+P3r+P4r+P5r == EF(0))
    a1, b, c3, c4, c5 = aa
    pre3s, pre4s = preimages(c3), preimages(c4)
    ys = row_values(b, xs, pre3s, pre4s, c5)
    pairs = [(xi, yi) for xi, yi in zip(xs, ys) if yi is not None and yi**p == yi]
    got = ratinterp([q[0] for q in pairs[:200]], [F(q[1]) for q in pairs[:200]])
    if got is None:
        print("  interpolation failed"); continue
    P = R(list(got[0]))
    tests += 1
    z = (P(a1) == 0)
    zeros += z
    print("  deg P:", P.degree(), " terms:", len([c for c in got[0] if c != 0]),
          " P(a1)=0:", z, " P(a1+1)!=0:", P(a1+1) != 0)
print("zero tests:", zeros, "/", tests)
