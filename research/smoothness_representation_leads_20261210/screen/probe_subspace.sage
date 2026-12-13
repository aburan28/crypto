# Does the doubling quotient detect the structure that makes Gaudry-Diem work?
#
# The errata (E1) says kappa is not the right diagnostic: index calculus over
# F_{q^n} works because the descended system is algebraically easy, not because
# the factor base has additive structure. This probe tests that directly by
# measuring kappa for a *subspace* factor base over F_{2^n}, which is the base
# Gaudry-Diem actually uses, against a random base of the same size.
#
# If kappa(subspace) is close to 1, the instrument is blind to the structure
# that matters, and the errata's point is confirmed by measurement rather than
# by argument. If it is small, kappa does detect it and the diagnostic is more
# useful than the errata claims.
#
# Run: sage probe_subspace.sage
from sage.all import *

n = 12
F = GF(2**n, 'z')
z = F.gen()
set_random_seed(5)

# binary short Weierstrass: y^2 + x y = x^3 + a2 x^2 + a6
while True:
    a2, a6 = F.random_element(), F.random_element()
    if a6 == 0:
        continue
    try:
        E = EllipticCurve(F, [1, a2, 0, 0, a6])
        E.order()
        break
    except Exception:
        continue
print(f"F = GF(2^{n}), curve a2={a2}, a6={a6}, #E = {E.order()}")


def points_with_x_in(S):
    V = []
    for x in S:
        try:
            V.extend(E.lift_x(x, all=True))
        except Exception:
            pass
    return V


def kappa(V):
    seen = set()
    m = len(V)
    for i in range(m):
        for j in range(i, m):
            seen.add(V[i] + V[j])
    cap = m * (m + 1) // 2
    return len(seen), cap, (len(seen) / cap if cap else float('nan'))


for d in (3, 4, 5):
    # subspace spanned by 1, z, ..., z^(d-1): the Gaudry-Diem style base
    W = [sum((F(z)**i if (mask >> i) & 1 else F(0)) for i in range(d))
         for mask in range(2**d)]
    Vs = points_with_x_in(W)
    # random base of the same size, drawn from the whole field
    Wr = [F.random_element() for _ in range(len(W))]
    Vr = points_with_x_in(Wr)
    # an "interval" base: field elements whose polynomial representation is small
    Wi = [sum((z**j for j in range(n) if (i >> j) & 1), F(0))
          for i in range(1, len(W) + 1)]
    Vi = points_with_x_in(Wi)
    for name, V in (("subspace", Vs), ("random", Vr), ("interval", Vi)):
        s, cap, k = kappa(V)
        print(f"  d={d} |W|={len(W)} {name:9s} |V|={len(V):3d} |V+V|={s:5d} cap={cap:5d} kappa={float(k):.3f}")
