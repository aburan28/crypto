p = 103
K = GF(p^2, 'a')
E = EllipticCurve(GF(p), [-3, 0])   # y^2 = x(x-1)(x-2)

def theta(P):
    if P.is_zero():
        return None
    x = K(P[0])
    return [K(1), (x).sqrt(), (x-1).sqrt(), (x-2).sqrt()]

def mono(thP, thQ):
    return [thP[i]*thQ[j] for i in range(4) for j in range(4)]

samples = []
for _ in range(30):
    P = E.random_point(); Q = E.random_point()
    if P.is_zero() or Q.is_zero(): continue
    R = P + Q
    if R.is_zero(): continue
    samples.append((theta(P), theta(Q), theta(R)))

# Unknowns: 4 bilinear forms B_0..B_3, 16 coefficients each (64 total).
# Equations: B_k(P,Q) - theta_k(R) * B_0(P,Q) = 0 for k=1,2,3.
rows = []
for thP, thQ, thR in samples:
    m = mono(thP, thQ)
    for k in (1,2,3):
        row = [K(0)]*64
        for idx in range(16):
            row[k*16 + idx] = m[idx]
            row[0*16 + idx] = -thR[k]*m[idx]
        rows.append(row)
M = matrix(K, rows)
ns = M.right_kernel()
print("samples", len(samples), "nullity", ns.dimension())

if ns.dimension() > 0:
    v = ns.basis()[0]
    B = [[v[k*16 + i*4 + j] for j in range(4)] for i in range(4) for k in range(4)]
    # reorganize as B[k][i][j]
    Bk = [[[v[k*16 + i*4 + j] for j in range(4)] for i in range(4)] for k in range(4)]
    def apply(thP, thQ):
        return [sum(Bk[k][i][j]*thP[i]*thQ[j] for i in range(4) for j in range(4)) for k in range(4)]
    ok = 0; tot = 0
    for thP, thQ, thR in samples[:10]:
        out = apply(thP, thQ)
        if out[0] != 0 and all(out[k] == thR[k]*out[0] for k in range(4)):
            ok += 1
        tot += 1
    print("verify", ok, "/", tot)
    print("B0 row0", Bk[0][0])
else:
    print("no bilinear map in this coordinate model")
