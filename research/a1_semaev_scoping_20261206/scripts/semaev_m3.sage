"""A1 scoping: is the m=3 Semaev system solvable sub-enumeration at small |F|?"""
from sage.all import GF, PolynomialRing, EllipticCurve
from random import Random
import itertools, time

p = 1009
F = GF(p)
A, B = -3, 1
E = EllipticCurve(F, [A, B])
L = 10
rng = Random(int(3))

R = PolynomialRing(F, names=("X1", "X2", "X3", "X4", "Z"))
X1, X2, X3, X4, Z = R.gens()
S3 = ((X1 - X2)**2 * X3**2
      - 2*((X1 + X2)*(X1*X2 + A) + 2*B)*X3
      + (X1*X2 - A)**2 - 4*B*(X1 + X2))
S4 = S3(X1=X1, X2=X2, X3=Z).resultant(S3(X1=X3, X2=X4, X3=Z), Z)
print("S4 degrees:", [S4.degree(v) for v in (X1, X2, X3, X4)])

def base_points(L):
    pts = []
    for x in range(1, L+1):
        rhs = (x**3 + A*x + B) % p
        if rhs == 0:
            pts.append(E((x, 0)))
        elif pow(rhs, (p-1)//2, p) == 1:
            y = int(F(rhs).sqrt())
            pts.append(E((x, y))); pts.append(E((x, p-y)))
    return pts

FB = base_points(L)
print("factor base size", len(FB))

A1, A2, A3 = (FB[rng.randrange(len(FB))] for _ in range(3))
Rp = A1 + A2 + A3
xR = int(Rp[0])
print("S4 on a decomposition:", S4(X1=int(A1[0]), X2=int(A2[0]), X3=int(A3[0]), X4=xR))

cnt_box = 0
t0 = time.time()
for x1, x2, x3 in itertools.product(range(1, L+1), repeat=3):
    if S4(X1=x1, X2=x2, X3=x3, X4=xR) == 0:
        cnt_box += 1
t_box = time.time() - t0
print("interval solutions:", cnt_box, "in", round(t_box, 3), "s for", L**3, "triples")

Rz = PolynomialRing(F, "t"); t = Rz.gen()
def roots_in_x3(x1, x2):
    vals = [S4(X1=x1, X2=x2, X3=c, X4=xR) for c in range(5)]
    f = Rz.lagrange_polynomial(list(zip(range(5), vals)))
    return len(f.roots())

samples = 2000
tot = 0
t0 = time.time()
for _ in range(samples):
    tot += roots_in_x3(rng.randrange(p), rng.randrange(p))
dt = time.time() - t0
print("mean roots in x3 per (x1,x2):", round(tot / samples, 3), "sampling", round(dt, 2), "s")
print("extrapolated full solution count:", round(tot / samples * p * p))
print("expected interval solutions L^3/p:", round(L**3 / p, 2))
