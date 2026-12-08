"""C19: j=0 CM at m=3 - does the order-6 orbit still pay at density one?"""
from sage.all import GF, ZZ, EllipticCurve, set_random_seed
from operator import xor

p = 1000003
F = GF(p)
E = EllipticCurve(F, [0, 5]); n = ZZ(E.order())
assert n.is_prime()
zeta = F.multiplicative_generator() ** ((p - 1) // 3)
def phi(R): return E((zeta*R[0], R[1])) if not R.is_zero() else R
G = [lambda R: R, phi, lambda R: phi(phi(R)), lambda R: -R,
     lambda R: -phi(R), lambda R: -phi(phi(R))]

# orbit-stable base from interval reps
S = {}
for x in range(1, 331):
    r = F(x**3 + 5)
    if not (r == 0 or r.is_square()): continue
    pts = [E((x,0))] if r == 0 else [E((x, r.sqrt())), E((x, -r.sqrt()))]
    for Pt in pts:
        for g in G:
            Q = g(Pt); S[(int(Q[0]), int(Q[1]))] = Q
base = list(S.values())
cols = {(int(A[0]), int(A[1])): i for i, A in enumerate(base)}
key = lambda R: (0,0) if R.is_zero() else (int(R[0]), int(R[1]))

table = {}
for A in base:
    for C in base:
        table.setdefault(key(A + C), (A, C))
print("base", len(base), "pairs", len(table), flush=True)

# density of the 3-sum set: |F|^3 / n
print("predicted 3-sum density", round(len(base)**3 / n, 2), flush=True)

set_random_seed(31)
P = E.random_point()
while P.order() != n: P = E.random_point()

def rank_add(piv, m):
    x = m
    while x:
        b = x.bit_length()-1; q = piv.get(b)
        if q is None: piv[b] = x; return True
        x = xor(x, q)
    return False

def go(rows_per_dec, max_decs=4000, max_tries=None):
    decs = []; tries = 0
    limit = max_tries or 80*max_decs
    while len(decs) < max_decs and tries < limit:
        tries += 1
        u = int(ZZ.random_element(n)); v = int(ZZ.random_element(n))
        R = u*P + v*P
        for A3 in base:
            pr = table.get(key(R - A3))
            if pr is not None:
                decs.append((pr[0], pr[1], A3)); break
    piv = {}; rk = 0
    for k, (A1, A2, A3) in enumerate(decs):
        imgs = G if rows_per_dec == 6 else [G[0]]
        for g in imgs:
            m = (1 << cols[key(g(A1))]) | (1 << cols[key(g(A2))]) | (1 << cols[key(g(A3))])
            if rank_add(piv, m): rk += 1
        if rk >= len(base):
            return {"decs_to_full": k+1, "tries": tries, "rank": rk}
    return {"decs_to_full": None, "tries": tries, "rank": rk, "decs": len(decs)}

print("m=3, 1 row/dec:", go(1), flush=True)
print("m=3, 6 rows/dec:", go(6), flush=True)
