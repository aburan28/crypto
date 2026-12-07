import itertools, time
p = 2147483629
F = GF(p)
K.<w> = GF(p**6)          # lcm(1,2,3): every phi-fibre splits here
a0 = F(1)
s = F(3).sqrt(); i = F(-1).sqrt(); om = (-1 + i*s)/2
assert om**3 == 1 and om != 1
E = EllipticCurve(K, [0, 1, 0, 2*K(a0), K(a0)**2])
T = E(K(0), K(a0))
EF = EllipticCurve(F, [0, 1, 0, 2*a0, a0**2])
print("p =", p, " p%12 =", p % 12, " 3T =", 3*T, " deg K =", K.degree())

def phi(P):
    if P.is_zero(): return K(-1)
    x, y = P[0], P[1]
    den = -s*y + i*(x + 3*a0)
    if den == 0: return None
    return (s*y + i*(x + 3*a0)) / den

def rndF():
    while True:
        P = EF.random_point()
        if not P.is_zero() and P[1] != 0: return P

print("equivariance:", all(phi(E(K(P[0]), K(P[1])) + T) == om*phi(E(K(P[0]), K(P[1]))) for P in [rndF() for _ in range(10)]))
print("phi(-P)=1/phi(P):", all(phi(-E(K(P[0]), K(P[1]))) == 1/phi(E(K(P[0]), K(P[1]))) for P in [rndF() for _ in range(10)]))

Rx.<x> = PolynomialRing(K)
def preimages(a):
    a = K(a)
    if a == 1 or a == -1: return None
    c = i*(a - 1)/(s*(a + 1))
    cub = (c*(x + 3*a0))**2 - (x**3 + x**2 + 2*a0*x + a0**2)
    rr = cub.roots()
    if len(rr) != 3: return None
    return [E(r, c*(r + 3*a0)) for r, m in rr]

for a in [F(2), F(3), F(5), F(7), F(11), F(13)]:
    q = preimages(a)
    print("preimages(%2d):" % a, None if q is None else ([phi(P) == K(a) for P in q], len(set(q))))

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

# n=3 cross-check
def invs3(a1, a2, a3):
    c = [a1**3, a2**3, a3**3]
    return sum(c), c[0]*c[1] + c[0]*c[2] + c[1]*c[2], a1*a2*a3
mons = [(al, be, ga) for al in range(0, 8) for be in range(0, 5) for ga in range(0, 8)
        if 3*al + 6*be + 3*ga <= 18]
def phiF(P):
    x, y = F(P[0]), F(P[1])
    return (s*y + i*(x + 3*a0)) / (-s*y + i*(x + 3*a0))
def sample3F():
    while True:
        P1 = rndF(); P2 = rndF(); P3p = -(P1 + P2)
        if P3p.is_zero() or P3p[1] == 0: continue
        a = (phiF(P1), phiF(P2), phiF(P3p))
        if 0 in a: continue
        return a
rows = []
while len(rows) < 100:
    a1, a2, a3 = sample3F()
    s1, s2, e3 = invs3(a1, a2, a3)
    rows.append([s1**al * s2**be * e3**ga for (al, be, ga) in mons])
M = Matrix(F, rows)
print("P3 collocation nullity:", len(mons) - M.rank())
v = M.right_kernel().basis()[0]
P3c = {m: v[k] for k, m in enumerate(mons) if v[k] != 0}
print("P3 terms:", len(P3c))
def P3eval(a1, a2, a3):
    s1, s2, e3 = invs3(F(a1), F(a2), F(a3))
    return sum(c * s1**al * s2**be * e3**ga for (al, be, ga), c in P3c.items())
ratios = []
for _ in range(6):
    a1, a2, a3 = F.random_element(), F.random_element(), F.random_element()
    o = oracle([a1, a2], a3); vv = P3eval(a1, a2, a3)
    if o is not None and vv != 0: ratios.append(o/vv)
print("n=3 oracle/P3 ratios:", ratios, " constant:", len(set(ratios)) == 1)

# exponent check
X1, X2, a3, a4 = F(2), F(3), F(5), F(7)
pre = [preimages(X1), preimages(X2), preimages(a3), preimages(a4)]
vals = []
for tup in itertools.product(*pre):
    S = E(0)
    for P in tup: S = S + P
    vals.append(phi(-S))
print("distinct values among 81:", len(set(vals)))

t0 = time.time()
for _ in range(20):
    oracle([F.random_element(), F.random_element(), a3, a4], F(9))
dt = time.time() - t0
print("oracle %.4f s/eval -> 82x82 = %.1f min" % (dt/20, dt/20*82*82/60))
