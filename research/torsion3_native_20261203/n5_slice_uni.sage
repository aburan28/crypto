import itertools, time, random
p = 2147483629
F = GF(p)
K.<w> = GF(p**6)
a0 = F(1)
s = F(3).sqrt(); i = F(-1).sqrt()
E = EllipticCurve(K, [0, 1, 0, 2*K(a0), K(a0)**2])
T = E(K(0), K(a0))
Rx.<x> = PolynomialRing(K)
R.<X> = PolynomialRing(F)

def phi(P):
    if P.is_zero(): return K(-1)
    x, y = P[0], P[1]
    den = -s*y + i*(x + 3*a0)
    return None if den == 0 else (s*y + i*(x + 3*a0))/den

def preimages(a):
    a = K(a)
    if a == 1 or a == -1: return None
    c = i*(a - 1)/(s*(a + 1))
    cub = (c*(x + 3*a0))**2 - (x**3 + x**2 + 2*a0*x + a0**2)
    rr = cub.roots()
    return [E(r, c*(r + 3*a0)) for r, m in rr] if len(rr) == 3 else None

def oracle(vals, X):
    pre = [preimages(a) for a in vals]
    if any(q is None for q in pre): return None
    prod = K(1)
    for tup in itertools.product(*pre):
        S = E(0)
        for P in tup: S = S + P
        z = phi(-S)
        if z is None: return None
        prod *= (K(X) - z)
    return prod

a3, a4, a5 = F(2), F(3), F(5)
b = F(7)
pts = []
t0 = time.time()
for k in range(1, 260):
    xv = F(k)
    y = oracle([xv, b, a3, a4], a5)
    if y is None: continue
    assert y**p == y, "value not in F_p"
    pts.append((xv, F(y)))
print("good points %d, time %.1f s" % (len(pts), time.time()-t0))
D = 81
xs = [q[0] for q in pts[:200]]; ys = [q[1] for q in pts[:200]]
N = len(xs)
A = Matrix(F, [[xi**k for k in range(D+1)] + [-yi*xi**k for k in range(D+1)] for xi,yi in zip(xs,ys)])
norm = vector(F, [F(0)]*(D+1) + [xs[0]**k for k in range(D+1)])
A = A.stack(Matrix(F, [list(norm)]))
rhs = vector(F, [F(0)]*N + [F(1)])
print("system", A.nrows(), "x", A.ncols())
sol = None
for attempt in range(60):
    sel = random.sample(range(A.nrows()), 2*D+2)
    As = A[sel, :]
    if As.rank() == 2*D+2:
        sol = As.solve_right(vector(F, [rhs[t] for t in sel]))
        break
print("solved:", sol is not None)
if sol is not None:
    res = A*sol - rhs
    print("residual nonzero:", sum(1 for v in res if v != 0), "of", len(res))
    pc = sol[:D+1]; qc = sol[D+1:]
    P = R(list(pc)); Q = R(list(qc))
    print("deg P", P.degree(), " deg Q", Q.degree(), " Q(x0)=1:", Q(xs[0]) == 1)
    ho = [F(k) for k in range(2000, 2015)]
    errs = 0; checked = 0
    for xv in ho:
        y = oracle([xv, b, a3, a4], a5)
        if y is None: continue
        checked += 1; errs += (P(xv) - F(y)*Q(xv) != 0)
    print("held-out mismatches:", errs, "/", checked)
    nz = [(k, pc[k]) for k in range(D+1) if pc[k] != 0]
    print("P nonzero coefficients:", len(nz))
    print("P top:", nz[-6:])
    print("Q nonzero coefficients:", len([k for k in range(D+1) if qc[k] != 0]))
    print("Q coeffs:", [(k,qc[k]) for k in range(D+1) if qc[k]!=0][:10])
    pre2 = preimages(b); pre3 = preimages(a3); pre4 = preimages(a4); pre5 = preimages(a5)
    zeros = 0; tot = 0
    for P2 in pre2:
        for P3 in pre3:
            for P4 in pre4:
                for P5 in pre5:
                    P1 = -(P2 + P3 + P4 + P5)
                    a1 = phi(P1)
                    if a1 is None or a1 == 0: continue
                    if a1**p != a1: continue
                    tot += 1; zeros += (P(F(a1)) == 0)
    print("zeros on decompositions:", zeros, "/", tot)
