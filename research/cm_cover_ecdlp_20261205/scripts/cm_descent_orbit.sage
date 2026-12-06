"""C18: orbit-closed target sets cut the DESCENT count (2x generic, 6x j=0)."""
from sage.all import GF, ZZ, EllipticCurve, set_random_seed
import time
from operator import xor

p = 1000003
F = GF(p)

def build(a, b, orbit6):
    E = EllipticCurve(F, [a, b]); n = ZZ(E.order())
    assert n.is_prime()
    zeta = F.multiplicative_generator() ** ((p - 1) // 3)
    def phi(R): return E((zeta*R[0], R[1])) if not R.is_zero() else R
    G = ([lambda R: R, phi, lambda R: phi(phi(R)), lambda R: -R,
          lambda R: -phi(R), lambda R: -phi(phi(R))] if orbit6
         else [lambda R: R, lambda R: -R])
    reps = 330 if orbit6 else 1001
    base = []
    for x in range(1, reps + 1):
        r = F(x**3 + a*x + b)
        if r == 0: pts = [E((x, 0))]
        elif r.is_square():
            y = r.sqrt(); pts = [E((x, y)), E((x, -y))]
        else: continue
        for Pt in pts:
            for g in G: base.append(g(Pt))
    # dedupe
    seen = set(); uniq = []
    for Q in base:
        key = (int(Q[0]), int(Q[1])) if not Q.is_zero() else (0, 0)
        if key not in seen:
            seen.add(key); uniq.append(Q)
    return E, n, uniq, G

def key(R): return (0, 0) if R.is_zero() else (int(R[0]), int(R[1]))

def table_of(base):
    t = {}
    for A in base:
        for C in base:
            t.setdefault(key(A + C), (A, C))
    return t

def canon(R, G):
    return min((g(R) for g in G), key=key)

def run(a, b, orbit6, N=3000, seed=17, timing_reps=5):
    E, n, base, G = build(a, b, orbit6)
    tab = table_of(base)
    set_random_seed(seed)
    P = E.random_point()
    while P.order() != n: P = E.random_point()
    targets = [int(ZZ.random_element(n))*P + int(ZZ.random_element(n))*P for _ in range(N)]

    # (i) open set: one descent per target
    def descents_open(tg):
        hit = 0
        for R in tg:
            if tab.get(key(R)) is not None: hit += 1
        return hit

    # (ii) orbit-closed: canonicalise target, one descent per class,
    #      then derive the other |G|-1 rows for free
    def descents_closed(tg):
        classes = {}
        for R in tg:
            c = canon(R, G)
            classes.setdefault(key(c), (c, []))[1].append(R)
        hit_classes = 0; hit_rows = 0
        for c, members in classes.values():
            pr = tab.get(key(c))
            if pr is None: continue
            hit_classes += 1
            for R in members:
                # derive the decomposition of R from that of c:
                # find g with g(c) = R, then g(pr) decomposes R
                for g in G:
                    if key(g(c)) == key(R):
                        assert g(pr[0]) + g(pr[1]) == R
                        hit_rows += 1
                        break
        return hit_classes, hit_rows, len(classes)

    # timing: many repetitions of the descent loop
    t0 = time.perf_counter()
    for _ in range(timing_reps):
        ho = descents_open(targets)
    t_open = (time.perf_counter() - t0) / timing_reps
    t0 = time.perf_counter()
    for _ in range(timing_reps):
        hc, hr, nclass = descents_closed(targets)
    t_closed = (time.perf_counter() - t0) / timing_reps

    print(f"curve=({a},{b}) orbit6={orbit6} base={len(base)} table={len(tab)}")
    print(f"  open:    targets {N}, descents {N}, hits {ho}, === {round(ho/N,3)}, time {round(t_open,4)} s")
    print(f"  closed:  targets {N}, classes {nclass}, descents {nclass}, "
          f"hit-classes {hc}, rows derived {hr}, time {round(t_closed,4)} s")
    print(f"  descent count ratio {round(N/nclass,3)}x, wall ratio {round(t_open/t_closed,2)}x")
    return dict(N=N, base=len(base), nclass=nclass,
                ratio=N/nclass, t_open=t_open, t_closed=t_closed,
                hits_open=ho, hits_rows=hr)

print("=== neg / open comparison ===")
run(-3, 1, False)
print("=== CM j=0, order 6 ===")
run(0, 5, True)
