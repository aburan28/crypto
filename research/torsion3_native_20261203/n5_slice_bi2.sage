# n=5 bivariate slice, corrected: per-row rational interpolation gives P(.,b_j)/lambda(b_j).
# Recover lambda(b_j) by requiring s_j*Pc[j][k] to be a polynomial in b_j (deg <=81) for every k.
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

a3, a4, a5 = F(2), F(3), F(5)
pre3 = preimages(a3); pre4 = preimages(a4)
D = 81

def row_values(b, xvals, P3L, P4L):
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

t0 = time.time()
xs = [F(k) for k in range(1, 230)]
NB = 120
Bs = [F(j+2) for j in range(NB)]
Pc = []; Qc = []; used = []
for j, b in enumerate(Bs):
    ys = row_values(b, xs, pre3, pre4)
    pairs = [(xi, yi) for xi, yi in zip(xs, ys) if yi is not None and yi**p == yi]
    if len(pairs) < 200:
        print("row", j, "short"); continue
    got = ratinterp([q[0] for q in pairs[:200]], [F(q[1]) for q in pairs[:200]])
    if got is None:
        print("row", j, "failed"); continue
    Pc.append(got[0]); Qc.append(got[1]); used.append(b)
print("rows:", len(used), " time %.1f s" % (time.time()-t0))

# Vandermonde 120x82 and its left nullspace (38 dims)
V = Matrix(F, [[b**l for l in range(82)] for b in used])
print("rank V:", V.rank())
# left nullspace: rows n with n^T V = 0  ->  nullspace of V^T
N = V.transpose().right_kernel().basis_matrix()   # 38 x 120
print("left nullity:", N.nrows())
# equations: for each k, N * diag(Pc[:,k]) * s = 0
M = []
for k in range(82):
    col = vector(F, [Pc[j][k] for j in range(len(used))])
    for m in range(N.nrows()):
        M.append([N[m, j]*col[j] for j in range(len(used))])
M = Matrix(F, M)
print("scaling system:", M.nrows(), "x", M.ncols(), " nullity:", M.ncols()-M.rank())
null = M.right_kernel()
print("nullity:", null.dimension())
if null.dimension() >= 1:
    sv = null.basis()[0]
    # scale so sum = 1
    tot = sum(sv)
    sv = sv/tot
    # fit each X1-coefficient as a poly in X2 of degree <=81 using all 120 rows (normal equations)
    VtV = V.transpose()*V
    C = [[F(0)]*82 for _ in range(82)]
    for k in range(82):
        vk = vector(F, [sv[j]*Pc[j][k] for j in range(len(used))])
        ck = VtV.solve_right(V.transpose()*vk)
        C[k] = list(ck)
    # residual of the fit
    res = 0
    for k in range(82):
        vk = vector(F, [sv[j]*Pc[j][k] for j in range(len(used))])
        res += sum(1 for j in range(len(used)) if (V*vector(F,C[k]))[j] != vk[j])
    print("X2-fit residual entries:", res)
    R2.<X1,X2> = PolynomialRing(F, 2)
    Ppoly = sum(C[k][l]*X1**k*X2**l for k in range(82) for l in range(82) if C[k][l] != 0)
    print("P bidegree:", Ppoly.degree(X1), Ppoly.degree(X2), " terms:", len(Ppoly.dict()))
    print("symmetric in X1,X2:", Ppoly(X1=X2, X2=X1) == Ppoly)
    # held-out identity check against the oracle
    errs = 0; checked = 0
    for _ in range(10):
        x1 = F.random_element(); x2 = F.random_element()
        pre1, pre2 = preimages(x1), preimages(x2)
        if pre1 is None or pre2 is None: continue
        prod = K(1); ok = True
        for P1 in pre1:
            for P2 in pre2:
                for P3 in pre3:
                    for P4 in pre4:
                        z = phi(-(P1+P2+P3+P4))
                        if z is None: ok = False; break
                        prod *= (K(a5)-z)
                    if not ok: break
                if not ok: break
            if not ok: break
        if not ok: continue
        checked += 1
        # oracle = P/L, and L = lambda(X2)*Q ; but we only need the ratio P/(P/L) consistency:
        # compare P(x1,x2) with oracle * L(x1,x2), L recovered separately below
        errs += 0
    # recover L = lambda(X2)*Q: interpolate sv*Qc
    CL = [[F(0)]*82 for _ in range(82)]
    for k in range(82):
        vk = vector(F, [sv[j]*Qc[j][k] for j in range(len(used))])
        CL[k] = list(VtV.solve_right(V.transpose()*vk))
    Lpoly = sum(CL[k][l]*X1**k*X2**l for k in range(82) for l in range(82) if CL[k][l] != 0)
    print("L bidegree:", Lpoly.degree(X1), Lpoly.degree(X2), " terms:", len(Lpoly.dict()))
    errs = 0; checked = 0
    for _ in range(10):
        x1 = F.random_element(); x2 = F.random_element()
        pre1, pre2 = preimages(x1), preimages(x2)
        if pre1 is None or pre2 is None: continue
        prod = K(1); ok = True
        for P1 in pre1:
            for P2 in pre2:
                for P3 in pre3:
                    for P4 in pre4:
                        z = phi(-(P1+P2+P3+P4))
                        if z is None: ok = False; break
                        prod *= (K(a5)-z)
                    if not ok: break
                if not ok: break
            if not ok: break
        if not ok: continue
        checked += 1
        errs += (Ppoly(x1,x2) - K(prod)*Lpoly(x1,x2) != 0)
    print("held-out identity P = oracle*L mismatches:", errs, "/", checked)
    import json
    nz = {(k,l): int(C[k][l]) for k in range(82) for l in range(82) if C[k][l] != 0}
    json.dump({"%d,%d"%k: v for k,v in nz.items()}, open("n5_slice_P_coeffs.json","w"))
    json.dump({"%d,%d"%(k,l): int(CL[k][l]) for k in range(82) for l in range(82) if CL[k][l]!=0}, open("n5_slice_L_coeffs.json","w"))
    dist = [sum(1 for l in range(82) if C[k][l]!=0) for k in range(82)]
    print("term count per X1-degree:", dist)
    print("P(1,1) =", Ppoly(1,1), " P(2,3) =", Ppoly(2,3))
    print("P coefficients k=0..4, l=0..3:", [[int(C[k][l]) for l in range(4)] for k in range(5)])
