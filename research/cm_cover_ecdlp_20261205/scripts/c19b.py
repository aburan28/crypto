"""C19 (fixed): p=2^31-1, m=3, full-rank cost with orbit images (j=0) and
negation image (generic). Pure-Python affine arithmetic."""
import random, time
from operator import xor

p = 2**31 - 1
def add(P, Q, a):
    if P is None: return Q
    if Q is None: return P
    x1, y1 = P; x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0: return None
        lam = (3*x1*x1 + a) * pow(2*y1, p-2, p) % p
    else:
        lam = (y2 - y1) * pow(x2 - x1, p-2, p) % p
    x3 = (lam*lam - x1 - x2) % p
    return (x3, (lam*(x1 - x3) - y1) % p)
def mul(k, P, a):
    R = None
    while k:
        if k & 1: R = add(R, P, a)
        P = add(P, P, a); k >>= 1
    return R
def lift(x, a, b):
    rr = (x*x*x + a*x + b) % p
    if rr == 0: return (x, 0)
    if pow(rr, (p-1)//2, p) != 1: return None
    return (x, pow(rr, (p+1)//4, p))
def neg(P): return None if P is None else (P[0], (-P[1]) % p)
def rank_add(piv, m):
    while m:
        b = m.bit_length()-1; q = piv.get(b)
        if q is None: piv[b] = m; return True
        m = xor(m, q)
    return False
def decs_to_full(decs, cols, imgs, ncols):
    piv = {}; rk = 0
    for k, tup in enumerate(decs):
        for im in imgs:
            m = 0
            for A in tup: m |= 1 << cols[im(A)]
            if rank_add(piv, m): rk += 1
        if rk >= ncols: return k+1
    return None

def experiment(a, b, reps, orbit6, label, dec_limit, cofactor, subgroup, tries_factor=6):
    zeta = next(pow(h, (p-1)//3, p) for h in range(2, 50) if pow(h, (p-1)//3, p) != 1)
    assert zeta != 1 and pow(zeta, 3, p) == 1
    print(f"[{label}] zeta {zeta}", flush=True)
    def phi(P): return None if P is None else (zeta*P[0] % p, P[1])
    imgs = ([lambda P: P, phi, lambda P: phi(phi(P)), neg,
             lambda P: neg(phi(P)), lambda P: neg(phi(phi(P)))] if orbit6
            else [lambda P: P, neg])

    base = []; seen = set()
    for x in range(1, reps+1):
        Q0 = lift(x, a, b)
        if Q0 is None: continue
        pts = [Q0] if Q0[1] == 0 else [Q0, neg(Q0)]
        for Q in pts:
            Qr = mul(cofactor, Q, a) if cofactor > 1 else Q
            if Qr is None: continue
            for g in imgs:
                W = g(Qr)
                if W not in seen: seen.add(W); base.append(W)
    cols = {A: i for i, A in enumerate(base)}
    print(f"[{label}] base {len(base)}  predicted 3-sum density {len(base)**3/subgroup:.2f}", flush=True)

    t0 = time.time(); table = {}
    for A in base:
        for C in base: table.setdefault(add(A, C, a), (A, C))
    print(f"[{label}] pair table {len(table)} in {time.time()-t0:.1f}s", flush=True)

    rnd = random.Random(101)
    while True:
        Q = lift(rnd.randrange(2, p), a, b)
        if Q is None: continue
        P = mul(cofactor, Q, a)
        if P is not None and mul(subgroup, P, a) is None: break
    decs = []; tries = 0
    t0 = time.time()
    while len(decs) < dec_limit and tries < tries_factor*dec_limit:
        tries += 1
        R = add(mul(rnd.randrange(1, subgroup), P, a),
                mul(rnd.randrange(1, subgroup), P, a), a)
        for A3 in base:
            pr = table.get(add(R, neg(A3), a))
            if pr is not None:
                decs.append((pr[0], pr[1], A3)); break
    print(f"[{label}] decs {len(decs)} from {tries} tries in {time.time()-t0:.1f}s", flush=True)

    d1 = decs_to_full(decs, cols, [imgs[0]], len(base))
    dk = decs_to_full(decs, cols, imgs, len(base))
    g = None if (not d1 or not dk) else round(d1/dk, 2)
    print(f"[{label}] to full rank: 1 row/dec = {d1}, {len(imgs)} rows/dec = {dk}, gain {g}x", flush=True)
    print("RESULT", label, len(base), d1, dk, g, flush=True)

t0 = time.time()
# j = 0, p+1 = 13 * 165188041 -> subgroup r
experiment(0, 5, 216, True, "p31-j0-m3", 2000, 13, 165188041)
print("elapsed", round(time.time()-t0,1), flush=True)
