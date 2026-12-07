"""CM vs generic curve: pair-sum decomposition coverage and cost at the same p."""
from sage.all import GF, ZZ, EllipticCurve, is_prime

p = 1000003
assert ZZ(p).is_prime() and p % 3 == 1
F = GF(p)
B = int(p**0.5) + 1

def find_prime_order(a, b0=1, b1=2000, tag=""):
    for bb in range(b0, b1):
        if (4*a**3 + 27*bb**2) % p == 0:
            continue
        E = EllipticCurve(F, [a, bb])
        n = ZZ(E.order())
        if n.is_prime():
            return E, n, bb
    return None

# CM j=0 curve
got_cm = find_prime_order(0)
# generic curve y^2 = x^3 - 3x + b
got_gen = find_prime_order(-3)
print("CM:", got_cm[2], got_cm[1], " generic:", got_gen[2], got_gen[1], " B", B)

def coverage(E, B, samples=200, seed=1):
    from sage.all import set_random_seed
    set_random_seed(seed)
    pts = [E((x, y)) for x in range(1, B+1)
           for y in (F(x**3 + E.a4()*x + E.a6()).sqrt() if F(x**3 + E.a4()*x + E.a6()).is_square() else None,)
           if y is not None]
    # include both signs
    P = []
    for x in range(1, B+1):
        r = F(x**3 + E.a4()*x + E.a6())
        if r == 0: P.append(E((x,0)))
        elif r.is_square():
            y = r.sqrt(); P.append(E((x,y))); P.append(E((x,-y)))
    table = set()
    for A in P:
        for C in P:
            table.add(A + C)
    hits = 0
    for _ in range(samples):
        R = E.random_point()
        if any((R - A) in table for A in P):
            hits += 1
    dens = len(P)**2 / p
    return {"points": len(P), "pairs": len(P)*(len(P)+1)//2, "hits": hits,
            "rate": round(hits/samples,3), "density": round(dens,3)}

import time
for tag, got in (("CM", got_cm), ("generic", got_gen)):
    E = got[0]
    t0 = time.time(); r = coverage(E, B); t1 = time.time()
    r["time_s"] = round(t1-t0,2); r["curve"] = tag
    print(r)
