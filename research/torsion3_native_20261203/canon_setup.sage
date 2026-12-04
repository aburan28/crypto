# Canonical-coset phi at p = 2^31-1: matrix on {1, 1/x, y/x}, omega-eigenvector, checks, n=3.
p = 2**31 - 1
assert p.is_prime()
F = GF(p)
print("p =", p, " p%3 =", p % 3, " p%4 =", p % 4, " 2^31-1 =", 2**31-1)
E = EllipticCurve(F, [0, 1, 0, 2, 1])     # y^2 = x^3 + x^2 + 2x + 1
T = E(0, 1)
print("3T =", 3*T, " disc =", E.discriminant())
s3 = F(-3).sqrt()
om = (-1 + s3)/2
assert om**3 == 1 and om != 1
print("s3^2 =", s3*s3, " omega^3 =", om**3, " omega =", om)

def basis(P):
    x, y = P[0], P[1]
    return vector(F, [F(1), 1/x, y/x])

pts = []
while len(pts) < 3:
    P = E.random_point()
    if P.is_zero() or P[0] == 0: continue
    if (P+T).is_zero() or (P+T)[0] == 0: continue
    pts.append(P)

B = Matrix(F, [basis(P) for P in pts])
assert B.rank() == 3
N = Matrix(F, 3, 3)
fs = [lambda P: F(1), lambda P: 1/P[0], lambda P: P[1]/P[0]]
for k, f in enumerate(fs):
    vals = vector(F, [f(P+T) for P in pts])
    col = B.solve_right(vals)
    for j in range(3):
        N[j, k] = col[j]
print("numerical N =", N)
Nc = Matrix(F, [[1, -F(1)/2, F(1)/2], [0, -F(1)/2, F(3)/2], [0, -F(1)/2, -F(1)/2]])
print("matches closed form:", N == Nc)
print("N^3 = I:", N**3 == Matrix.identity(F, 3), " det =", N.det())
print("charpoly factor:", N.charpoly().factor())

Kv = (N - om*Matrix.identity(F, 3)).right_kernel()
print("omega eigenspace dim:", Kv.dimension())
v = Kv.basis()[0]
print("raw v =", v, " v2 zero?", v[2] == 0)
v = v/v[2]
print("normalised v =", v, " v1 =", v[1], " v1^2 =", v[1]**2, " v1 = +-1?", v[1]**2 == 1)

def phi(P):
    if P.is_zero(): return None
    x, y = P[0], P[1]
    if x == 0: return None
    return (v[0]*x + v[1] + v[2]*y)/x

ok = 0; bad = 0
for _ in range(50):
    P = E.random_point()
    if P.is_zero() or P[0] == 0 or (P+T)[0] == 0: continue
    z1, z2 = phi(P), phi(P+T)
    if z1 is None or z2 is None: continue
    if z2 == om*z1: ok += 1
    else: bad += 1
print("equivariance on 50 points: ok %d bad %d" % (ok, bad))

# preimages over GF(p^6)
K.<w> = GF(p**6)
EK = EllipticCurve(K, [0, 1, 0, 2*K(1), K(1)**2])
vK = [K(t) for t in v]
Rx.<x> = PolynomialRing(K)
def preimages(A):
    A = K(A)
    a_lin = (A - vK[0])/vK[2]
    b_lin = -vK[1]/vK[2]
    cub = (a_lin*x + b_lin)**2 - (x**3 + x**2 + 2*K(1)*x + K(1)**2)
    rr = cub.roots()
    return [EK(r, a_lin*r + b_lin) for r, m in rr] if len(rr) == 3 else None

def phiK(P):
    if P.is_zero(): return None
    x, y = P[0], P[1]
    if x == 0: return None
    return (vK[0]*x + vK[1] + vK[2]*y)/x

for A in [F(2), F(3), F(5), F(7)]:
    q = preimages(A)
    print("preimages(%d):" % A, None if q is None else ([phiK(P) == K(A) for P in q], len(set(q))))

# n=3 collocation check: expect 22 terms
def phiF(P):
    x, y = F(P[0]), F(P[1])
    return (v[0]*x + v[1] + v[2]*y)/x
def invs3(a1, a2, a3):
    c = [a1**3, a2**3, a3**3]
    return sum(c), c[0]*c[1] + c[0]*c[2] + c[1]*c[2], a1*a2*a3
mons = [(al, be, ga) for al in range(0, 8) for be in range(0, 5) for ga in range(0, 8)
        if 3*al + 6*be + 3*ga <= 18]
def sample3():
    while True:
        P1 = E.random_point(); P2 = E.random_point(); P3 = -(P1+P2)
        if P3.is_zero(): continue
        if P1.is_zero() or P2.is_zero() or P1[0] == 0 or P2[0] == 0 or P3[0] == 0: continue
        a = (phiF(P1), phiF(P2), phiF(P3))
        if 0 in a: continue
        return a
rows = []
while len(rows) < 100:
    a1, a2, a3 = sample3()
    s1, s2, e3 = invs3(a1, a2, a3)
    rows.append([s1**al * s2**be * e3**ga for (al, be, ga) in mons])
M = Matrix(F, rows)
print("n=3 collocation nullity:", len(mons) - M.rank())
if len(mons) - M.rank() == 1:
    vv = M.right_kernel().basis()[0]
    nz = [(m, vv[k]) for k, m in enumerate(mons) if vv[k] != 0]
    print("n=3 terms:", len(nz))
    print("n=3 support:", [m for m, c in nz])
