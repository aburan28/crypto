# Canonical-coset slice at p = 2^31-1: sage n5_slice_canon.sage <a3> <a4> <a5> <tag>
import sys, itertools, time, random, json
p = Integer(sys.argv[5]) if len(sys.argv) > 5 else 2**31 - 1
assert p.is_prime()
a3v, a4v, a5v = Integer(sys.argv[1]), Integer(sys.argv[2]), Integer(sys.argv[3])
tag = sys.argv[4]
F = GF(p)
K.<w> = GF(p**6)
E = EllipticCurve(F, [0, 1, 0, 2, 1])
T = E(0, 1)
assert 3*T == E(0)
s3 = F(-3).sqrt(); om = (-1 + s3)/2
assert om**3 == 1 and om != 1
EK = EllipticCurve(K, [0, 1, 0, 2*K(1), K(1)**2])
Rx.<x> = PolynomialRing(K)
R.<X> = PolynomialRing(F)

# --- matrix on {1, 1/x, y/x} and omega-eigenvector
def basis(P):
    x_, y_ = P[0], P[1]
    return vector(F, [F(1), 1/x_, y_/x_])
pts = []
while len(pts) < 3:
    P = E.random_point()
    if P.is_zero() or P[0] == 0 or (P+T)[0] == 0: continue
    pts.append(P)
B = Matrix(F, [basis(P) for P in pts])
N = Matrix(F, 3, 3)
for k, f in enumerate([lambda P: F(1), lambda P: 1/P[0], lambda P: P[1]/P[0]]):
    col = B.solve_right(vector(F, [f(P+T) for P in pts]))
    for j in range(3): N[j, k] = col[j]
Nc = Matrix(F, [[1, -F(1)/2, F(1)/2], [0, -F(1)/2, F(3)/2], [0, -F(1)/2, -F(1)/2]])
assert N == Nc, "matrix does not match closed form"
v = (N - om*Matrix.identity(F, 3)).right_kernel().basis()[0]
v = v/v[2]
vK = [K(t) for t in v]
print("tag %s p %d triple (%d,%d,%d) v=%s" % (tag, p, a3v, a4v, a5v, v))

def phiK(P):
    if P.is_zero(): return None
    x_, y_ = P[0], P[1]
    if x_ == 0: return None
    return (vK[0]*x_ + vK[1] + vK[2]*y_)/x_

def phiF(P):
    x_, y_ = F(P[0]), F(P[1])
    return (v[0]*x_ + v[1] + v[2]*y_)/x_

def preimages(A):
    A = K(A)
    a_lin = (A - vK[0])/vK[2]
    b_lin = -vK[1]/vK[2]
    cub = (a_lin*x + b_lin)**2 - (x**3 + x**2 + 2*K(1)*x + K(1)**2)
    rr = cub.roots()
    return [EK(r, a_lin*r + b_lin) for r, m in rr] if len(rr) == 3 else None

a3, a4, a5 = F(a3v), F(a4v), F(a5v)
pre3 = preimages(a3); pre4 = preimages(a4)
print("preimages: a3 %s a4 %s" % (pre3 is not None, pre4 is not None))
D = 81

def row_values(b, xvals, P3L, P4L, c5):
    pre2 = preimages(b)
    out = []
    for xv in xvals:
        pre1 = preimages(xv)
        if pre1 is None: out.append(None); continue
        S12 = [P1+P2 for P1 in pre1 for P2 in pre2]
        S34 = [P3+P4 for P3 in P3L for P4 in P4L]
        prod = K(1); ok = True
        for A in S12:
            for B2 in S34:
                z = phiK(-(A+B2))
                if z is None: ok = False; break
                prod *= (K(c5)-z)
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

t0 = time.time()
xs = [F(k) for k in range(1, 230)]
NB = 120
Bs = [F(j+2) for j in range(NB)]
Pc = []; Qc = []; used = []
for j, b in enumerate(Bs):
    ys = row_values(b, xs, pre3, pre4, a5)
    pairs = [(xi, yi) for xi, yi in zip(xs, ys) if yi is not None and yi**p == yi]
    if len(pairs) < 200:
        print("row", j, "short", len(pairs)); continue
    got = ratinterp([q[0] for q in pairs[:200]], [F(q[1]) for q in pairs[:200]])
    if got is None:
        print("row", j, "failed"); continue
    Pc.append(got[0]); Qc.append(got[1]); used.append(b)
print("rows: %d time %.1f s" % (len(used), time.time()-t0))
if len(used) == NB:
    V = Matrix(F, [[b**l for l in range(82)] for b in used])
    Nl = V.transpose().right_kernel().basis_matrix()
    M = []
    for k in range(82):
        col = vector(F, [Pc[j][k] for j in range(NB)])
        for m in range(Nl.nrows()):
            M.append([Nl[m, j]*col[j] for j in range(NB)])
    M = Matrix(F, M)
    print("scaling system %dx%d nullity %d" % (M.nrows(), M.ncols(), M.ncols()-M.rank()))
    null = M.right_kernel()
    if null.dimension() >= 1:
        sv = null.basis()[0]; sv = sv/sum(sv)
        VtV = V.transpose()*V
        C = [[F(0)]*82 for _ in range(82)]; CL = [[F(0)]*82 for _ in range(82)]
        for k in range(82):
            vk = vector(F, [sv[j]*Pc[j][k] for j in range(NB)])
            C[k] = list(VtV.solve_right(V.transpose()*vk))
            vk2 = vector(F, [sv[j]*Qc[j][k] for j in range(NB)])
            CL[k] = list(VtV.solve_right(V.transpose()*vk2))
        R2.<X1,X2> = PolynomialRing(F, 2)
        Ppoly = sum(C[k][l]*X1**k*X2**l for k in range(82) for l in range(82) if C[k][l] != 0)
        Lpoly = sum(CL[k][l]*X1**k*X2**l for k in range(82) for l in range(82) if CL[k][l] != 0)
        nz = [(k,l) for k in range(82) for l in range(82) if C[k][l] != 0]
        good = sum(1 for (k,l) in nz if k % 3 == l % 3)
        print("P bidegree %s %s terms %d (k=l mod3 %d violations %d)" % (Ppoly.degree(X1), Ppoly.degree(X2), len(nz), good, len(nz)-good))
        print("L bidegree %s %s terms %d" % (Lpoly.degree(X1), Lpoly.degree(X2), len(Lpoly.dict())))
        print("symmetric: %s" % (Ppoly(X1=X2, X2=X1) == Ppoly))
        print("per-degree counts:", [sum(1 for l in range(82) if C[k][l]!=0) for k in range(12)], "...")
        errs = 0; checked = 0
        for _ in range(10):
            x1 = F.random_element(); x2 = F.random_element()
            p1, p2 = preimages(x1), preimages(x2)
            if p1 is None or p2 is None: continue
            prod = K(1); ok = True
            for P1 in p1:
                for P2 in p2:
                    for P3 in pre3:
                        for P4 in pre4:
                            z = phiK(-(P1+P2+P3+P4))
                            if z is None: ok = False; break
                            prod *= (K(a5)-z)
                        if not ok: break
                    if not ok: break
                if not ok: break
            if not ok: continue
            checked += 1
            errs += (Ppoly(x1,x2) - K(prod)*Lpoly(x1,x2) != 0)
        print("held-out P=oracle*L mismatches: %d / %d" % (errs, checked))
        json.dump({"%d,%d"%kl: int(C[kl[0]][kl[1]]) for kl in nz}, open("n5_slice_canon_P_%s.json"%tag,"w"))
        json.dump({"%d,%d"%(k,l): int(CL[k][l]) for k in range(82) for l in range(82) if CL[k][l]!=0}, open("n5_slice_canon_L_%s.json"%tag,"w"))
        def rndF():
            while True:
                Q = E.random_point()
                if not Q.is_zero() and Q[0] != 0: return Q
        zt = 0; ztot = 0
        for _ in range(2):
            while True:
                Q1, Q2, Q3, Q4 = rndF(), rndF(), rndF(), rndF()
                Q5 = -(Q1+Q2+Q3+Q4)
                if Q5.is_zero() or Q5[0] == 0: continue
                aa = [phiF(Q) for Q in (Q1,Q2,Q3,Q4,Q5)]
                if 0 in aa: continue
                break
            c3, c4, c5 = aa[2], aa[3], aa[4]
            pre3s, pre4s = preimages(c3), preimages(c4)
            ys = row_values(aa[1], xs, pre3s, pre4s, c5)
            pairs = [(xi, yi) for xi, yi in zip(xs, ys) if yi is not None and yi**p == yi]
            if len(pairs) < 200: print("  zero-test row short"); continue
            got = ratinterp([q[0] for q in pairs[:200]], [F(q[1]) for q in pairs[:200]])
            if got is None: print("  zero-test interp failed"); continue
            PP = R(list(got[0]))
            ztot += 1; zt += (PP(aa[0]) == 0)
            print("  zero test: deg %d terms %d P(a1)=0: %s P(a1+1)!=0: %s" %
                  (PP.degree(), len([c for c in got[0] if c != 0]), PP(aa[0]) == 0, PP(aa[0]+1) != 0))
        print("zero tests: %d / %d" % (zt, ztot))
print("DONE %s total %.1f s" % (tag, time.time()-t0))
