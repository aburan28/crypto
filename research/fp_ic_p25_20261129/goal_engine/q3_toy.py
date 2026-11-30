#!/usr/bin/env python3
"""Q3 toy: integer structure of small-x factor bases on prime-field curves.
All outputs [pcc:unverified]. Public synthetic parameters only.
Parts:
 A  minimal weighted-height integral model (a~p^(2/5), b~p^(3/5), natural x-scale p^(1/5))
 B  pair-sum height test: does x(P1+P2) have small rational height for small-x P1,P2?
 C  4-term relations among small-x points: bias mod small q / integer relations (sieve falsifier)
 D  positive controls for B and C
"""
import random, math, sys, time
from collections import defaultdict

def is_prime(n):
    if n < 2: return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % q == 0: return n == q
    d = n-1; s = 0
    while d % 2 == 0: d//=2; s+=1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x = pow(a,d,n)
        if x in (1,n-1): continue
        for _ in range(s-1):
            x = x*x % n
            if x == n-1: break
        else: return False
    return True

def prime34(start):
    n = start | 3
    while not (n % 4 == 3 and is_prime(n)): n += 4
    return n

def sqrtmod(a, p):  # p = 3 mod 4
    a %= p
    r = pow(a, (p+1)//4, p)
    return r if r*r % p == a else None

def add(P, Q, a, p):
    if P is None: return Q
    if Q is None: return P
    x1,y1 = P; x2,y2 = Q
    if x1 == x2:
        if (y1+y2) % p == 0: return None
        l = (3*x1*x1 + a) * pow(2*y1, -1, p) % p
    else:
        l = (y2-y1) * pow(x2-x1, -1, p) % p
    x3 = (l*l - x1 - x2) % p
    return (x3, (l*(x1-x3) - y1) % p)

def shortest2(z, p):
    """squared norm of shortest nonzero vector of lattice {(n,d): n = z d mod p} (Gauss)."""
    u = (p, 0); v = (z, 1)
    def n2(w): return w[0]*w[0] + w[1]*w[1]
    while True:
        if n2(u) < n2(v): u, v = v, u
        # now |v| <= |u|... reduce u by v
        m = round((u[0]*v[0]+u[1]*v[1]) / n2(v)) if n2(v) else 0
        if m == 0: break
        u = (u[0]-m*v[0], u[1]-m*v[1])
        if n2(u) >= n2(v): break
        u, v = v, u
    return min(n2(u), n2(v))

def part_A(p, rng):
    """find integral (a,b) in the F_p-isomorphism class of a random curve with minimal weighted height."""
    while True:
        A = rng.randrange(1, p); B = rng.randrange(1, p)
        if (4*A**3 + 27*B*B) % p: break
    c = pow(A, -3, p) * B*B % p          # need  b^2 = a^3 * c
    tau = 1.6 * p**0.1
    amax = int(tau**4)
    best = None
    for a in range(-amax, amax+1):
        if a == 0: continue
        b = sqrtmod(a**3 * c, p)
        if b is None: continue
        for bb in (b, p-b):
            bb = bb if bb < p//2 else bb - p
            h = max(abs(a)**0.25, abs(bb)**(1/6))
            # isomorphism: u^2 = b A /(B a)
            u2 = bb * A * pow(B*a, -1, p) % p
            if sqrtmod(u2, p) is None: continue   # twist, skip
            if (u2*u2 - a*pow(A,-1,p)) % p: continue  # u^4 = a/A check
            if best is None or h < best[0]: best = (h, a, bb, u2)
    return (A, B), best

def factor_base(a, b, p, X):
    pts = []
    for x in range(1, X+1):
        y = sqrtmod(x**3 + a*x + b, p)
        if y is None or y == 0: continue
        pts.append((x, y)); pts.append((x, p-y))
    return pts

def pair_sums(pts, a, p):
    S = defaultdict(list)
    n = len(pts)
    for i in range(n):
        Pi = pts[i]
        for j in range(i+1, n):
            Pj = pts[j]
            if Pi[0] == Pj[0]: continue
            S[add(Pi, Pj, a, p)].append((i, j))
    return S

def relations(pts, S):
    rel = set()
    for k, lst in S.items():
        if len(lst) < 2: continue
        for u in range(len(lst)):
            for v in range(u+1, len(lst)):
                a1, a2 = lst[u]; b1, b2 = lst[v]
                if len({a1,a2,b1,b2}) < 4: continue
                # A+B = C+D  ->  A+B-C-D = 0 ; store x of A,B and x of C,D, canonical order
                t1 = tuple(sorted((pts[a1][0], pts[a2][0])))
                t2 = tuple(sorted((pts[b1][0], pts[b2][0])))
                rel.add(tuple(sorted((t1, t2))))
    return list(rel)

def chi2_mod(vals_rel, vals_null, q):
    cr = [0]*q; cn = [0]*q
    for v in vals_rel: cr[v % q] += 1
    for v in vals_null: cn[v % q] += 1
    nr, nn = len(vals_rel), len(vals_null)
    chi = 0.0
    for k in range(q):
        e = nn and cn[k]/nn*nr
        if e > 0: chi += (cr[k]-e)**2/e
    return chi, q-1

def z_of_chi(chi, df):  # Wilson-Hilferty normal score
    return ((chi/df)**(1/3) - (1-2/(9*df))) / math.sqrt(2/(9*df))

def run(p, X, label, a, b, rng, nnull=200000):
    t0 = time.time()
    pts = factor_base(a, b, p, X)
    S = pair_sums(pts, a, p)
    rel = relations(pts, S)
    print(f"[{label}] p={p} X={X} |V|={len(pts)} pairs={sum(len(v) for v in S.values())} "
          f"4-relations={len(rel)} (model {len(pts)**4/ (8*24) /p * 1.0:.0f}*~c) t={time.time()-t0:.1f}s")
    # --- Part B: heights of pair sums
    xs = sorted({q[0] for q in pts})
    sample = []
    for _ in range(40000):
        i, j = rng.sample(range(len(pts)), 2)
        if pts[i][0] == pts[j][0]: continue
        z = add(pts[i], pts[j], a, p)
        if z is not None: sample.append(z[0])
    rnd = [rng.randrange(p) for _ in range(40000)]
    hs = [math.log(shortest2(z, p), p) / 2 for z in sample]
    hr = [math.log(shortest2(z, p), p) / 2 for z in rnd]
    thr = 0.40
    fs = sum(h < thr for h in hs)/len(hs); fr = sum(h < thr for h in hr)/len(hr)
    ms, mr = sum(hs)/len(hs), sum(hr)/len(hr)
    ks = 0.0
    a_, b_ = sorted(hs), sorted(hr)
    i = j = 0
    while i < len(a_) and j < len(b_):
        if a_[i] <= b_[j]: i += 1
        else: j += 1
        ks = max(ks, abs(i/len(a_) - j/len(b_)))
    print(f"   B pair-sum height (log_p of shortest rational rep): mean pairsum {ms:.4f} vs random {mr:.4f}; "
          f"frac<{thr}: {fs:.4f} vs {fr:.4f}; KS={ks:.4f} (null ~{1.36*math.sqrt(2/len(hs)):.4f} at 5%)")
    # --- Part C: mod-q bias in relations
    def stats(t1, t2):
        (x1, x2), (x3, x4) = t1, t2
        return {"s": x1+x2-x3-x4, "pr": x1*x2 - x3*x4, "sq": x1*x1+x2*x2-x3*x3-x4*x4, "sum": x1+x2+x3+x4}
    # null: random pair-of-pairs of V x-values (no relation)
    null = []
    for _ in range(nnull):
        i, j, k, l = (rng.choice(xs) for _ in range(4))
        null.append(stats(tuple(sorted((i, j))), tuple(sorted((k, l)))))
    rs = [stats(*r) for r in rel]
    out = []
    for name in ("s", "pr", "sq", "sum"):
        zmax = -9
        for q in (2, 3, 4, 5, 7, 8, 9, 11, 13, 16):
            chi, df = chi2_mod([r[name] for r in rs], [n[name] for n in null], q)
            zmax = max(zmax, z_of_chi(chi, df))
        out.append(f"{name}:{zmax:+.2f}")
    print(f"   C max z over q in {{2..16}} of mod-q bias, relations n={len(rel)}: " + " ".join(out))
    return pts, S, rel, rs, null, xs

def main():
    rng = random.Random(20261130)
    # ---- Part A
    print("== Part A: minimal weighted-height model")
    for lg in (3e6, 3e7, 3e8, 1e9):
        p = prime34(int(lg))
        t0 = time.time()
        (A, B), best = part_A(p, rng)
        h, a, b, u2 = best
        print(f"p={p}: random (A,B) ~ p; minimal model a={a} b={b}; "
              f"log_p|a|={math.log(abs(a),p):.3f} (pred 0.400) log_p|b|={math.log(abs(b),p):.3f} (pred 0.600) "
              f"x-scale tau^2={h**2:.1f} vs p^(1/5)={p**0.2:.1f}  t={time.time()-t0:.1f}s")
    # ---- Parts B, C
    print("== Parts B,C: p ~ 2e7, X=1500 (well above natural p^(1/5)=28, needed for statistics)")
    p = prime34(20_000_000)
    (A, B), best = part_A(p, rng)
    h, a, b, u2 = best
    print(f"minimal model a={a} b={b}")
    pts, S, rel, rs, null, xs = run(p, 1500, "minimal-model", a, b, rng)
    pts2, S2, rel2, rs2, null2, xs2 = run(p, 1500, "random-model(A,B)", A, B, rng)
    # ---- Part D positive controls
    print("== Part D positive controls")
    # D1: height detector sees genuine small-height rationals mapped mod p
    ctrl = []
    for _ in range(40000):
        n = rng.randrange(1, int(p**0.3)); d = rng.randrange(1, int(p**0.3))
        ctrl.append(n*pow(d, -1, p) % p)
    hc = [math.log(shortest2(z, p), p)/2 for z in ctrl]
    print(f"   D1 height of planted small rationals: mean {sum(hc)/len(hc):.4f} (random ~0.5); frac<0.40 = {sum(h<0.4 for h in hc)/len(hc):.4f}")
    # D2: mod-q detector sees injected bias: keep only relations with x1+x2 = x3+x4 (mod 3) -> bias in 's'
    inj = [r for r in rs if r["s"] % 3 == 0]
    zmax = max(z_of_chi(*chi2_mod([r["s"] for r in inj], [n["s"] for n in null], q)) for q in (2,3,4,5,7,8,9))
    print(f"   D2 injected mod-3 filter keeps {len(inj)}/{len(rs)}; detector max z on 's' = {zmax:+.1f}")
    # D3: mod-q detector on a 1% injected bias
    biased = [r for r in rs if (r["s"] % 5 != 1) or rng.random() < 0.99]
    zmax = max(z_of_chi(*chi2_mod([r["s"] for r in biased], [n["s"] for n in null], q)) for q in (5,))
    print(f"   D3 injected ~20%-level bias in one class of 5 (1% of rows removed from class): z={zmax:+.2f} (small effect, shows sensitivity floor)")

if __name__ == "__main__":
    main()
