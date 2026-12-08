"""CM relation-solving speedup: the full automorphism orbit (order 6) of a relation."""
from sage.all import GF, ZZ, EllipticCurve, matrix, QQ, set_random_seed

p = 1000003
F = GF(p)
E = EllipticCurve(F, [0, 5])
n = ZZ(E.order())
Fn = GF(n); d = Fn(-3).sqrt(); lam = int((Fn(-1) + d) / 2)
zeta = F.multiplicative_generator() ** ((p - 1) // 3)
assert lam*lam + lam + 1 == 0 or (lam*lam + lam + 1) % n == 0

def neg(R): return -R
def phi(R): return E((zeta*R[0], R[1])) if not R.is_zero() else R
# automorphisms: 1, phi, phi^2, -1, -phi, -phi^2 ; scalars lambda_g: 1, lam, lam^2, -1, -lam, -lam^2
G = [lambda R: R, phi, lambda R: phi(phi(R)), neg, lambda R: neg(phi(R)), lambda R: neg(phi(phi(R)))]
L = [1, lam, (lam*lam) % n, n-1, (-lam) % n, (-lam*lam) % n]

P = E.random_point()
while P.order() != n: P = E.random_point()

B = 1002
def base_orbit6(B, rep=330):
    S = set()
    for x in range(1, rep + 1):
        r = F(x**3 + 5)
        if not (r == 0 or r.is_square()): continue
        pts = [E((x,0))] if r == 0 else [E((x, r.sqrt())), E((x, -r.sqrt()))]
        for Pt in pts:
            for g in G:
                Q = g(Pt); S.add((int(Q[0]), int(Q[1])))
    return [E(q) for q in S]

def collect(base, K, seed=5, images=6):
    set_random_seed(seed)
    table = {}
    for A in base:
        for C in base:
            table.setdefault(A+C, (A, C))
    cols = {A: i for i, A in enumerate(base)}
    rows = []; decs = 0; tries = 0
    while decs < K and tries < 30*K:
        tries += 1
        u = int(ZZ.random_element(n)); v = int(ZZ.random_element(n))
        R = u*P + v*P
        pr = table.get(R)
        if pr is None: continue
        decs += 1
        for g, l in zip(G, L):
            A1, A2 = g(pr[0]), g(pr[1])
            row = [0]*len(base)
            row[cols[A1]] += 1; row[cols[A2]] += 1
            rows.append(row)
    M = matrix(QQ, rows)
    return {"base": len(base), "decompositions": decs, "rows": len(rows),
            "rank": M.rank(), "rank_per_dec": round(M.rank()/decs, 3) if decs else 0}

F6 = base_orbit6(B, rep=330)
print("orbit-6 base size", len(F6))
print(collect(F6, 150, images=6))
