"""C14: orbit-compressed pair table for the j=0 CM curve (build /6, probe x6)."""
from sage.all import GF, ZZ, EllipticCurve, set_random_seed
import time

p = 1000003
F = GF(p)
E = EllipticCurve(F, [0, 5])
n = ZZ(E.order())
zeta = F.multiplicative_generator() ** ((p - 1) // 3)

# Aut = C6: (x,y) -> (zeta^i x, +-y)
Aut = []
for i in range(3):
    for s in (1, -1):
        Aut.append((i, s))
def g_pt(R, i, s):
    if R.is_zero(): return R
    return E(((zeta**i) * R[0], s * R[1]))

# orbit-stable base
S = {}
for x in range(1, 331):
    r = F(x**3 + 5)
    if not (r == 0 or r.is_square()): continue
    pts = [E((x,0))] if r == 0 else [E((x, r.sqrt())), E((x, -r.sqrt()))]
    for Pt in pts:
        for (i, s) in Aut:
            Q = g_pt(Pt, i, s); S[(int(Q[0]), int(Q[1]))] = Q
base = list(S.values())
print("base", len(base))

def key(R): return (0,0) if R.is_zero() else (int(R[0]), int(R[1]))

# full table
t0 = time.time()
full = {}
for i in range(len(base)):
    for j in range(i, len(base)):
        full.setdefault(key(base[i]+base[j]), (base[i], base[j]))
t_full = time.time()-t0

# compressed table: one rep per pair orbit: A from orbit reps, B from all base
# orbit reps of base
seen = set(); reps = []
for A in base:
    if key(A) in seen: continue
    for (i, s) in Aut: seen.add(key(g_pt(A, i, s)))
    reps.append(A)
t0 = time.time()
comp = {}
for A in reps:
    for B in base:
        Sm = A + B
        # canonical rep = min over the orbit
        cands = [g_pt(Sm, i, s) for (i, s) in Aut]
        c = min(cands, key=lambda T: key(T))
        comp.setdefault(key(c), (A, B))
t_comp = time.time()-t0
print("full entries", len(full), "build s", round(t_full,2))
print("compressed entries", len(comp), "build s", round(t_comp,2), "reps", len(reps))

# search cost: 150 targets
set_random_seed(3)
P = E.random_point()
while P.order() != n: P = E.random_point()
tg = []
tries = 0
while len(tg) < 150 and tries < 20000:
    tries += 1
    u = int(ZZ.random_element(n)); v = int(ZZ.random_element(n))
    tg.append(u*P + v*P)

t0 = time.time()
hit_full = 0
for R in tg:
    if key(R) in full: hit_full += 1
t_search_full = time.time()-t0
t0 = time.time()
hit_comp = 0
for R in tg:
    if any(key(g_pt(R, i, s)) in comp for (i, s) in Aut): hit_comp += 1
t_search_comp = time.time()-t0
print("search full", hit_full, round(t_search_full,3), "s; compressed", hit_comp, round(t_search_comp,3), "s")
