"""C18b: canonicalising the target set - only an Aut-closed set saves descents."""
from sage.all import GF, ZZ, EllipticCurve, set_random_seed
import time

p = 1000003
F = GF(p)

def build(a, b, orbit6):
    E = EllipticCurve(F, [a, b]); n = ZZ(E.order()); assert n.is_prime()
    zeta = F.multiplicative_generator() ** ((p - 1) // 3)
    def phi(R): return E((zeta*R[0], R[1])) if not R.is_zero() else R
    G = ([lambda R: R, phi, lambda R: phi(phi(R)), lambda R: -R,
          lambda R: -phi(R), lambda R: -phi(phi(R))] if orbit6
         else [lambda R: R, lambda R: -R])
    base = []
    for x in range(1, (330 if orbit6 else 1001) + 1):
        r = F(x**3 + a*x + b)
        if r == 0: pts = [E((x, 0))]
        elif r.is_square():
            y = r.sqrt(); pts = [E((x, y)), E((x, -y))]
        else: continue
        for Pt in pts:
            for g in G: base.append(g(Pt))
    seen = set(); uniq = []
    for Q in base:
        q = (int(Q[0]), int(Q[1]))
        if q not in seen: seen.add(q); uniq.append(Q)
    return E, n, uniq, G

def key(R): return (0, 0) if R.is_zero() else (int(R[0]), int(R[1]))
def canon(R, G): return min((g(R) for g in G), key=key)

def run(a, b, orbit6, N=600, seed=23):
    E, n, base, G = build(a, b, orbit6)
    tab = set()
    for A in base:
        for C in base: tab.add(key(A + C))
    set_random_seed(seed)
    P = E.random_point()
    while P.order() != n: P = E.random_point()
    classes = [int(ZZ.random_element(n))*P + int(ZZ.random_element(n))*P for _ in range(N)]
    closed = [g(c) for c in classes for g in G]
    rand = [int(ZZ.random_element(n))*P + int(ZZ.random_element(n))*P for _ in closed]

    def stated(tg): return [key(R) for R in tg]
    def uncanon(tg):
        return sum(1 for R in tg if key(R) in tab)
    def canon_run(tg):
        seen = set(); desc = 0; hits = 0
        for R in tg:
            c = key(canon(R, G))
            if c in seen: continue
            seen.add(c); desc += 1
            if c in tab: hits += 1
        return desc, hits

    for label, tg in (("random", rand), ("Aut-closed", closed)):
        t0 = time.perf_counter(); hu = uncanon(tg); tu = time.perf_counter()-t0
        t0 = time.perf_counter(); d, hc = canon_run(tg); tc = time.perf_counter()-t0
        print(f"{'CM j=0' if orbit6 else 'generic':8s} |Aut|={len(G)} {label:11s} "
              f"targets={len(tg):5d}  uncanon desc={len(tg):5d} hits={hu:4d} {tu*1e3:7.1f} ms"
              f"   canon desc={d:4d} hits={hc:4d} {tc*1e3:8.1f} ms"
              f"   descent ratio {float(len(tg))/max(d,1):4.2f}x")

run(-3, 1, False)
run(0, 5, True)
