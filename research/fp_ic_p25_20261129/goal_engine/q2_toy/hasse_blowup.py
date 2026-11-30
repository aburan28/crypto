#!/usr/bin/env python3
"""Q2 toy: Hasse blow-up of an F_p cover, measured as pair-spectrum collision densities.

C : y^2 = x^6 + a x^4 + b x^2 + c  (bielliptic genus 2 over F_p)
E1: y^2 = t^3 + a t^2 + b t + c            (target, prime order r), pi1(x,y) = (x^2, y)
E2: Y^2 = X^3 + b X^2 + a c X + c^2        pi2(x,y) = (c/x^2, c y/x^3)
J(C) ~ E1 x E2 ; iota(D) = (pi1_* D, pi2_* D) has kernel of order <= 4.

Arm J : base V = {P in C(F_p): x in S}; unordered pairs {P1,P2}, image (S1,S2) in E1xE2.
Arm E1: base W = pi1(V) (deduplicated); unordered pairs; image S1 in E1.
Statistic: estimated image size = C(n,2)/collisions (collisions of distinct unordered pairs
with equal image, trivial pairs P2 = -P1 excluded).  Prediction: J image ~ #E1*#E2/<=4,
E1 image ~ r; ratio ~ #E2/<=4 ~ p.  Fixed seeds; no randomness beyond them.
"""
import sys, random, time, math
import numpy as np
from sympy import isprime, divisors

def chi_table(p):
    sq = np.zeros(p, dtype=np.int8) - 1
    ys = np.arange(p, dtype=np.int64)
    sq[(ys * ys) % p] = 1
    sq[0] = 0
    return sq

def count_cubic(p, chi, a2, a4, a6):
    x = np.arange(p, dtype=np.int64)
    f = (x * x % p * x + a2 * (x * x % p) + a4 * x + a6) % p
    return p + 1 + int(chi[f].astype(np.int64).sum())

def disc_cubic(a2, a4, a6):
    # disc of t^3 + a2 t^2 + a4 t + a6
    return (a2*a2*a4*a4 - 4*a4**3 - 4*a2**3*a6 - 27*a6*a6 + 18*a2*a4*a6)

def make_curve(p, rng, chi):
    while True:
        a, b, c = (rng.randrange(1, p) for _ in range(3))
        if disc_cubic(a, b, c) % p == 0 or disc_cubic(b, a*c % p, c*c % p) % p == 0:
            continue
        n1 = count_cubic(p, chi, a, b, c)
        if not isprime(n1) or n1 < p // 2:
            continue
        n2 = count_cubic(p, chi, b, a*c % p, c*c % p)
        if n2 % n1 == 0 or n1 == n2:
            continue
        return a, b, c, n1, n2

def adder(p, a2, a4):
    def add(P, Q):
        if P is None: return Q
        if Q is None: return P
        x1, y1 = P; x2, y2 = Q
        if x1 == x2:
            if (y1 + y2) % p == 0: return None
            lam = (3*x1*x1 + 2*a2*x1 + a4) * pow(2*y1, -1, p) % p
        else:
            lam = (y2 - y1) * pow(x2 - x1, -1, p) % p
        x3 = (lam*lam - a2 - x1 - x2) % p
        return (x3, (lam*(x1 - x3) - y1) % p)
    return add

def base_points(p, a, b, c, S, sqrt_tab):
    V = []
    for x in S:
        if x % p == 0: continue
        x2 = x*x % p
        f = (x2*x2 % p * x2 + a*x2 % p * x2 % p + b*x2 + c) % p
        y = sqrt_tab[f]
        if y < 0: continue
        V.append((x, y))
        if y != 0: V.append((x, p - y))
    return V

def collisions(images):
    seen = {}
    for im in images:
        seen[im] = seen.get(im, 0) + 1
    return sum(k*(k-1)//2 for k in seen.values())

def spectrum(p, add, pts, k):
    """collisions among images of unordered k-subsets (k=2,3) of pts, excluding subsets with an inverse pair."""
    n = len(pts)
    idx = {pt: i for i, pt in enumerate(pts)}
    inv = [idx.get((x, (p - y) % p), -1) for (x, y) in pts]
    seen = {}
    cnt = 0
    for i in range(n):
        for j in range(i, n) if k == 2 else range(i + 1, n):
            if inv[i] == j: continue
            sij = add(pts[i], pts[j])
            if k == 2:
                seen[sij] = seen.get(sij, 0) + 1; cnt += 1
            else:
                for l in range(j + 1, n):
                    if inv[i] == l or inv[j] == l: continue
                    s = add(sij, pts[l])
                    seen[s] = seen.get(s, 0) + 1; cnt += 1
    return cnt, sum(v*(v-1)//2 for v in seen.values())

def images(p, curve, S, sqrt_tab):
    a, b, c, n1, n2 = curve
    V = base_points(p, a, b, c, S, sqrt_tab)
    P1, P2 = [], []
    for (x, y) in V:
        P1.append(((x*x) % p, y))
        xi2 = pow(x*x % p, -1, p)
        P2.append((c*xi2 % p, c*y % p * xi2 % p * pow(x, -1, p) % p))
    return V, P1, P2

def run_cell(p, curve, S, sqrt_tab, k):
    a, b, c, n1, n2 = curve
    add1 = adder(p, a, b); add2 = adder(p, b, a*c % p)
    V, P1, P2 = images(p, curve, S, sqrt_tab)
    # J arm: image of each k-subset of V under iota=(pi1,pi2): combine both sums
    nV = len(V)
    inv = {}
    idx = {pt: i for i, pt in enumerate(V)}
    invi = [idx.get((x, (p - y) % p), -1) for (x, y) in V]
    seen = {}; nJ = 0
    for i in range(nV):
        for j in (range(i, nV) if k == 2 else range(i + 1, nV)):
            if invi[i] == j: continue
            s1 = add1(P1[i], P1[j]); s2 = add2(P2[i], P2[j])
            if k == 2:
                key = (s1, s2); seen[key] = seen.get(key, 0) + 1; nJ += 1
            else:
                for l in range(j + 1, nV):
                    if invi[i] == l or invi[j] == l: continue
                    key = (add1(s1, P1[l]), add2(s2, P2[l]))
                    seen[key] = seen.get(key, 0) + 1; nJ += 1
    cJ = sum(v*(v-1)//2 for v in seen.values())
    W = sorted(set(P1))
    nE, cE = spectrum(p, add1, W, k)
    estJ = nJ*(nJ-1)/2/cJ if cJ else float('inf')
    estE = nE*(nE-1)/2/cE if cE else float('inf')
    return dict(nV=nV, nW=len(W), nJ=nJ, nE=nE, cJ=cJ, cE=cE, estJ=estJ, estE=estE)

def main():
    k = int(sys.argv[1]); expo = 1/2 if k == 2 else 1/3
    targets = [int(t) for t in sys.argv[2:]]
    rng_master = random.Random(20261130)
    print(f"# k={k} (k-subset spectra: k=2 is the m=4 2+2 pair spectrum, k=3 the m=6 3+3)")
    print("p, d, seed, arm, #E1(r), #E2, nV, nW, nJ, nE, cJ, cE, imgJ_est, imgE_est, imgJ/imgE, #E2")
    rows = []
    for T in targets:
        p = T
        while True:
            p += 1
            if not isprime(p): continue
            ds = [d for d in divisors(p - 1) if d % 2 == 0 and 3.0*p**expo <= d <= 6.0*p**expo]
            if ds: break
        d = min(ds, key=lambda d: abs(d - 4.5*p**expo))
        chi = chi_table(p)
        sqrt_tab = [-1] * p
        for y in range(p): sqrt_tab[y*y % p] = y
        while True:
            g = rng_master.randrange(2, p)
            h = pow(g, (p - 1)//d, p)
            if all(pow(h, d//q, p) != 1 for q in set(f for f in range(2, d+1) if d % f == 0 and isprime(f))):
                break
        mu = [pow(h, kk, p) for kk in range(d)]
        for seed in (1, 2):
            rng = random.Random(1000*p + seed)
            curve = make_curve(p, rng, chi)
            for arm in ("mu_d", "random"):
                S = mu if arm == "mu_d" else rng.sample(range(1, p), d)
                t0 = time.time()
                r = run_cell(p, curve, S, sqrt_tab, k)
                q = r['estJ']/r['estE'] if (r['cJ'] and r['cE']) else float('nan')
                print(f"{p}, {d}, {seed}, {arm}, {curve[3]}, {curve[4]}, {r['nV']}, {r['nW']}, {r['nJ']}, {r['nE']}, "
                      f"{r['cJ']}, {r['cE']}, {r['estJ']:.4g}, {r['estE']:.4g}, {q:.4g}, {curve[4]}  ({time.time()-t0:.1f}s)", flush=True)
                rows.append((p, arm, q))
    for arm in ("mu_d", "random"):
        pts = [(math.log(p), math.log(q)) for (p, a, q) in rows if a == arm and q == q and q > 0 and q != float('inf')]
        n = len(pts)
        if n >= 2:
            mx = sum(x for x, _ in pts)/n; my = sum(y for _, y in pts)/n
            slope = sum((x-mx)*(y-my) for x, y in pts)/sum((x-mx)**2 for x, _ in pts)
            print(f"slope of log(imgJ/imgE1) vs log p, arm {arm}: {slope:.3f} (n={n})")

if __name__ == "__main__":
    main()
