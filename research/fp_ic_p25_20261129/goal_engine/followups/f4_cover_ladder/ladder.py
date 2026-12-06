#!/usr/bin/env python3
"""F4: prime ladder for the Q2 bielliptic-cover toy. Reuses q2_toy/hasse_blowup.py arithmetic
(chi_table, make_curve, adder, base_points, images); only the collision bookkeeping is packed
into ints (memory) and the cell driver/seeds/fit are new."""
import sys, os, time, math, hashlib, random, json
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "q2_toy"))
import hasse_blowup as H
from sympy import isprime, divisors
from multiprocessing import Pool

LADDER = {14: 170, 16: 265, 18: 420, 20: 600}   # target |V| for >=~150 expected J collisions (3+3)
NJ_CAP = 4.0e7

def seed64(k, cell):
    return int.from_bytes(hashlib.sha256(f"fp_ic_p25:F4:{k}:{cell}".encode()).digest()[:8], "big")

def pick_prime(e, dt):
    p = 2**e
    while True:
        p += 1
        if not isprime(p): continue
        ds = [d for d in divisors(p-1) if d % 2 == 0 and 0.98*dt <= d <= 1.1*dt]
        if ds: return p, min(ds, key=lambda d: abs(d-dt))

def pk(P, p):
    return (p, p) if P is None else P

def run(task):
    e, arm, k = task
    dt = LADDER[e]
    p, d = pick_prime(e, dt)
    cell = f"2^{e}:{arm}"
    s = seed64(k, cell); rng = random.Random(s)
    t0 = time.process_time()
    chi = H.chi_table(p)
    sqrt_tab = [-1]*p
    for y in range(p): sqrt_tab[y*y % p] = y
    curve = H.make_curve(p, rng, chi)
    a, b, c, n1, n2 = curve
    if arm == "mu_d":
        while True:
            g = rng.randrange(2, p); h = pow(g, (p-1)//d, p)
            if all(pow(h, d//q, p) != 1 for q in range(2, d+1) if d % q == 0 and isprime(q)): break
        S = [pow(h, i, p) for i in range(d)]
    else:
        S = rng.sample(range(1, p), d)
    add1 = H.adder(p, a, b); add2 = H.adder(p, b, a*c % p)
    V, P1, P2 = H.images(p, curve, S, sqrt_tab)
    nV = len(V)
    idx = {pt: i for i, pt in enumerate(V)}
    invi = [idx.get((x, (p-y) % p), -1) for (x, y) in V]
    W = sorted(set(P1))
    out = dict(cell=cell, e=e, arm=arm, k=k, seed=s, p=p, d=d, n1=n1, n2=n2, nV=nV, nW=len(W))
    # 3+3 : J arm and E1 arm
    def spec3(withJ):
        seen = {}; n = 0
        pts = V if withJ else W
        m = len(pts)
        inv = invi if withJ else [({pt: i for i, pt in enumerate(W)}).get((x, (p-y) % p), -1) for (x, y) in W]
        A = P1 if withJ else W
        for i in range(m):
            for j in range(i+1, m):
                if inv[i] == j: continue
                s1 = add1(A[i], A[j]); s2 = add2(P2[i], P2[j]) if withJ else None
                for l in range(j+1, m):
                    if inv[i] == l or inv[j] == l: continue
                    t1 = pk(add1(s1, A[l]), p)
                    key = t1[0]*p + t1[1]
                    if withJ:
                        t2 = pk(add2(s2, P2[l]), p); key = (key*p + t2[0])*p + t2[1]
                    seen[key] = seen.get(key, 0) + 1; n += 1
        return n, sum(v*(v-1)//2 for v in seen.values())
    def spec2(withJ):
        seen = {}; n = 0
        pts = V if withJ else W
        m = len(pts)
        inv = invi if withJ else [({pt: i for i, pt in enumerate(W)}).get((x, (p-y) % p), -1) for (x, y) in W]
        A = P1 if withJ else W
        for i in range(m):
            for j in range(i, m):
                if inv[i] == j: continue
                t1 = pk(add1(A[i], A[j]), p); key = t1[0]*p + t1[1]
                if withJ:
                    t2 = pk(add2(P2[i], P2[j]), p); key = (key*p + t2[0])*p + t2[1]
                seen[key] = seen.get(key, 0) + 1; n += 1
        return n, sum(v*(v-1)//2 for v in seen.values())
    nJ3 = math.comb(nV, 3)
    if nJ3 > NJ_CAP:
        out["capped"] = True
    out["k3J"] = spec3(True); out["k3E"] = spec3(False)
    out["k2J"] = spec2(True); out["k2E"] = spec2(False)
    out["cpu"] = time.process_time() - t0
    return out

if __name__ == "__main__":
    tasks = [(e, arm, k) for e in LADDER for arm in ("mu_d", "random") for k in (1, 2)]
    if len(sys.argv) > 1: tasks = [t for t in tasks if t[0] in [int(x) for x in sys.argv[1:]]]
    tasks.sort(key=lambda t: -t[0])
    res = []
    with Pool(3) as pool:
        for r in pool.imap_unordered(run, tasks):
            res.append(r); print(json.dumps(r), flush=True)
    json.dump(res, open("raw_results.json", "w"), indent=1)
    print("TOTAL_CPU_MIN", sum(r["cpu"] for r in res)/60)
