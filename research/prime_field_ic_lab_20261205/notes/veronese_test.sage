p = 1009
F = GF(p)
E = EllipticCurve(F, [0, 7])

def f(P):
    if P.is_zero(): return None
    x = F(P[0]); y = F(P[1])
    return [F(1), x, y, x*x, x*y, y*y]

samples = []
for _ in range(40):
    P = E.random_point(); Q = E.random_point()
    if P.is_zero() or Q.is_zero(): continue
    R = P + Q
    if R.is_zero(): continue
    samples.append((f(P), f(Q), f(R)))

d = 6
n = d*d
# Unknowns: d bilinear forms B_0..B_{d-1}, each d*d coefficients.
rows = []
for fP, fQ, fR in samples:
    m = [fP[i]*fQ[j] for i in range(d) for j in range(d)]
    for k in range(1, d):
        row = [F(0)]*(d*n)
        for idx in range(n):
            row[k*n + idx] = m[idx]
            row[idx] = -fR[k]*m[idx]
        rows.append(row)
M = matrix(F, rows)
ns = M.right_kernel()
print("samples", len(samples), "unknowns", d*n, "nullity", ns.dimension())
if ns.dimension() > 0:
    v = ns.basis()[0]
    Bk = [[[v[k*n + i*d + j] for j in range(d)] for i in range(d)] for k in range(d)]
    def apply(fP, fQ):
        return [sum(Bk[k][i][j]*fP[i]*fQ[j] for i in range(d) for j in range(d)) for k in range(d)]
    ok = 0
    for fP, fQ, fR in samples:
        out = apply(fP, fQ)
        if out[0] != 0 and all(out[k] == fR[k]*out[0] for k in range(d)): ok += 1
    print("verify", ok, "/", len(samples))

# Associativity test on the first nullspace vector.
v = ns.basis()[0]
Bk = [[[v[k*n + i*d + j] for j in range(d)] for i in range(d)] for k in range(d)]
def Bprod(fP, fQ):
    return [sum(Bk[k][i][j]*fP[i]*fQ[j] for i in range(d) for j in range(d)) for k in range(d)]
def prop(a, b):
    # a proportional to b?
    idx = next((i for i in range(d) if b[i] != 0), None)
    if idx is None: return False
    lam = a[idx]/b[idx]
    return all(a[i] == lam*b[i] for i in range(d))

ok_assoc = 0; ok_comm = 0; trials = 20
for _ in range(trials):
    P = E.random_point(); Q = E.random_point(); R = E.random_point()
    if P.is_zero() or Q.is_zero() or R.is_zero(): continue
    fP, fQ, fR = f(P), f(Q), f(R)
    left = Bprod(Bprod(fP, fQ), fR)
    right = Bprod(fP, Bprod(fQ, fR))
    ok_assoc += prop(left, right)
    ok_comm += prop(Bprod(fP, fQ), Bprod(fQ, fP))
print("assoc", ok_assoc, "/", trials, "comm", ok_comm, "/", trials)

# Intersect with symmetry B_{kij}=B_{kji} (the group is abelian).
S = []
for k in range(d):
    for i in range(d):
        for j in range(i+1, d):
            row = [F(0)]*(d*n)
            row[k*n + i*d + j] = F(1)
            row[k*n + j*d + i] = F(-1)
            S.append(row)
M2 = M.stack(matrix(F, S))
ns2 = M2.right_kernel()
print("symmetric nullity", ns2.dimension())
if ns2.dimension() > 0:
    v2 = ns2.basis()[0]
    Bk2 = [[[v2[k*n + i*d + j] for j in range(d)] for i in range(d)] for k in range(d)]
    def B2(fP, fQ):
        return [sum(Bk2[k][i][j]*fP[i]*fQ[j] for i in range(d) for j in range(d)) for k in range(d)]
    okv = oka = 0
    for _ in range(20):
        P = E.random_point(); Q = E.random_point(); R = E.random_point()
        if P.is_zero() or Q.is_zero() or R.is_zero(): continue
        fP, fQ, fR = f(P), f(Q), f(R)
        out = B2(fP, fQ)
        if out[0] != 0 and all(out[k] == fR[k]*out[0] for k in range(d)): okv += 1
        left = B2(B2(fP, fQ), fR); right = B2(fP, B2(fQ, fR))
        oka += prop(left, right)
    print("sym verify", okv, "/20 assoc", oka, "/20")
