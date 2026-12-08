"""Relation-solving speedup from the negation map (any curve) and the j=0 orbit (CM)."""
from sage.all import GF, ZZ, EllipticCurve, matrix, QQ, set_random_seed

p = 1000003
F = GF(p)

def run(a, b, label, rows_per_dec, K=150, B=1001, seed=9):
    E = EllipticCurve(F, [a, b]); n = ZZ(E.order())
    assert n.is_prime(), (label, n)
    P = E.random_point()
    while P.order() != n: P = E.random_point()
    base = []
    for x in range(1, B+1):
        r = F(x**3 + a*x + b)
        if r == 0: base.append(E((x,0)))
        elif r.is_square():
            y = r.sqrt(); base.append(E((x,y))); base.append(E((x,-y)))
    cols = {A: i for i, A in enumerate(base)}
    table = {}
    for A in base:
        for C in base: table.setdefault(A+C, (A, C))
    set_random_seed(seed)
    rws = []; decs = 0; tries = 0
    while decs < K and tries < 30*K:
        tries += 1
        u = int(ZZ.random_element(n)); v = int(ZZ.random_element(n))
        R = u*P + v*P
        pr = table.get(R)
        if pr is None: continue
        decs += 1
        for (A1, A2) in [pr, (-pr[0], -pr[1])]:
            row = [0]*len(base)
            row[cols[A1]] += 1; row[cols[A2]] += 1
            rws.append(row)
    M = matrix(QQ, rws)
    print(label, "base", len(base), "decs", decs, "rows", len(rws), "rank", M.rank(),
          "rank_per_dec", round(M.rank()/decs, 3))

run(-3, 1, "generic y^2=x^3-3x+1 (negation 2 rows)", 2)
run(0, 5, "CM j=0 y^2=x^3+5 (phi orbit 6 rows)", 6)
