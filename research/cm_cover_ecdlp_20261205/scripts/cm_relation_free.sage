"""C13: the automorphism-stable base is free - same collection cost, 2x/5.6x rows."""
from sage.all import GF, ZZ, EllipticCurve, matrix, QQ, set_random_seed
import time

p = 1000003
F = GF(p)

def setup(a, b, orbit6):
    E = EllipticCurve(F, [a, b]); n = ZZ(E.order())
    assert n.is_prime()
    zeta = F.multiplicative_generator() ** ((p - 1) // 3)
    def phi(R): return E((zeta*R[0], R[1])) if not R.is_zero() else R
    G = [lambda R: R, phi, lambda R: phi(phi(R)), lambda R: -R,
         lambda R: -phi(R), lambda R: -phi(phi(R))] if orbit6 else [lambda R: R, lambda R: -R]
    S = set()
    reps = 330 if orbit6 else 1001
    for x in range(1, reps + 1):
        r = F(x**3 + a*x + b)
        if not (r == 0 or r.is_square()): continue
        pts = [E((x, 0))] if r == 0 else [E((x, r.sqrt())), E((x, -r.sqrt()))]
        for Pt in pts:
            for g in G:
                Q = g(Pt); S.add((int(Q[0]), int(Q[1])))
    return E, n, [E(q) for q in S], G

def collect(E, n, base, G, K=150, seed=9):
    set_random_seed(seed)
    P = E.random_point()
    while P.order() != n: P = E.random_point()
    cols = {A: i for i, A in enumerate(base)}
    table = {}
    for A in base:
        for C in base: table.setdefault(A+C, (A, C))
    decs_list = []; tries = 0
    t0 = time.time()
    while len(decs_list) < K and tries < 30*K:
        tries += 1
        u = int(ZZ.random_element(n)); v = int(ZZ.random_element(n))
        R = u*P + v*P
        pr = table.get(R)
        if pr is None: continue
        decs_list.append(pr)
    dt = time.time() - t0          # search cost only (pair-table lookups)
    rws = []
    for pr in decs_list:
        for g in G:
            A1, A2 = g(pr[0]), g(pr[1])
            row = [0]*len(base)
            row[cols[A1]] += 1; row[cols[A2]] += 1
            rws.append(row)
    decs = len(decs_list)
    M = matrix(QQ, rws)
    return {"base": len(base), "decs": decs, "rows": len(rws), "rank": M.rank(),
            "rank_per_dec": round(M.rank()/decs, 3),
            "collect_s": round(dt, 2), "ms_per_dec": round(1000*dt/decs, 2)}

E, n, base, G = setup(-3, 1, orbit6=False)
print("generic interval (negation):", collect(E, n, base, G))
E, n, base, G = setup(0, 5, orbit6=True)
print("CM j=0 orbit-stable (order 6):", collect(E, n, base, G))
