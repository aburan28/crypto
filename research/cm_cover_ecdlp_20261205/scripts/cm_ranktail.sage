"""C17: full-rank (rank-tail) cost with 1 vs 2 vs 6 rows per decomposition."""
from sage.all import GF, ZZ, EllipticCurve, set_random_seed
from operator import xor

p = 1000003
F = GF(p)

def build(a, b, orbit6, reps=None):
    E = EllipticCurve(F, [a, b]); n = ZZ(E.order())
    zeta = F.multiplicative_generator() ** ((p - 1) // 3)
    def phi(R): return E((zeta*R[0], R[1])) if not R.is_zero() else R
    G = [lambda R: R, phi, lambda R: phi(phi(R)), lambda R: -R,
         lambda R: -phi(R), lambda R: -phi(phi(R))] if orbit6 else [lambda R: R, lambda R: -R]
    S = {}
    for x in range(1, (reps or (330 if orbit6 else 1001)) + 1):
        r = F(x**3 + a*x + b)
        if not (r == 0 or r.is_square()): continue
        pts = [E((x,0))] if r == 0 else [E((x, r.sqrt())), E((x, -r.sqrt()))]
        for Pt in pts:
            for g in G:
                Q = g(Pt); S[(int(Q[0]), int(Q[1]))] = Q
    return E, n, list(S.values()), G

def collect(E, n, base, G, max_decs=6000, seed=11):
    set_random_seed(seed)
    P = E.random_point()
    while P.order() != n: P = E.random_point()
    cols = {A: i for i, A in enumerate(base)}
    table = {}
    for A in base:
        for C in base: table.setdefault(A+C, (A, C))
    decs = []
    tries = 0
    while len(decs) < max_decs and tries < 60*max_decs:
        tries += 1
        u = int(ZZ.random_element(n)); v = int(ZZ.random_element(n))
        R = u*P + v*P
        pr = table.get(R)
        if pr is not None: decs.append(pr)
    return decs

def rank_full(decs, cols, reps, ncols):
    piv = {}
    def add(m):
        nonlocal piv
        x = m
        while x:
            bb = x.bit_length()-1; q = piv.get(bb)
            if q is None:
                piv[bb] = x; return True
            x = xor(x, q)
        return False
    rk = 0
    for k, pr in enumerate(decs):
        for g in reps:
            A1, A2 = g(pr[0]), g(pr[1])
            m = (1<<cols[(int(A1[0]),int(A1[1]))]) | (1<<cols[(int(A2[0]),int(A2[1]))])
            if add(m): rk += 1
        if rk >= ncols:
            return {"decs_to_full": k+1, "rows": (k+1)*len(reps), "rank": rk}
    return {"decs_to_full": None, "rows": len(decs)*len(reps), "rank": rk}

for label, (a, b, orbit6) in (("generic", (-3, 1, False)), ("CM j=0", (0, 5, True))):
    E, n, base, G = build(a, b, orbit6)
    decs = collect(E, n, base, G)
    cols = {(int(A[0]), int(A[1])): i for i, A in enumerate(base)}
    print(label, "base", len(base), "decs collected", len(decs))
    print("  1 row/dec:", rank_full(decs, cols, [G[0]], len(base)))
    if not orbit6:
        print("  2 rows/dec (negation):", rank_full(decs, cols, G, len(base)))
    else:
        print("  6 rows/dec (orbit):", rank_full(decs, cols, G, len(base)))
