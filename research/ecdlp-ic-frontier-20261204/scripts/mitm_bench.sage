import math, random
from sage.all import *

def prime_order_curve(bits):
    p = next_prime(2**(bits-1))
    while True:
        E = EllipticCurve(GF(p), [-3, 1])
        n = E.order()
        if n.is_prime():
            return p, E, n
        p = next_prime(p)

rows = []
for bits in (20, 24, 28, 32):
    p, E, n = prime_order_curve(bits)
    B = int(math.ceil(3.0*float(p)**(1.0/6.0)))
    fb, x = [], 1
    while len(fb) < B:
        pts = E.lift_x(GF(p)(x), all=True)
        if pts: fb.append(pts[0])
        x += 1
    # 3-sum table (with repetition), counting point additions
    sums, ops_build = {}, 0
    for i in range(B):
        for j in range(i, B):
            pij = fb[i] + fb[j]; ops_build += 1
            for k in range(j, B):
                s = pij + fb[k]; ops_build += 1
                sums.setdefault(s, (i, j, k))
    trials, ops_match, ok = 20, 0, 0
    for _ in range(trials):
        R = E.random_point()
        for s, (i, j, k) in sums.items():
            ops_match += 1
            if (R - s) in sums:
                ok += 1
                break
    total = float(ops_build) + float(ops_match) / trials
    rows.append((bits, p, B, len(sums), total, ok))
    print(f"bits={bits} p={p} B={B} table={len(sums)} ops/decomp={float(total):.0f} found={ok}/{trials}")

xs = [math.log(r[1]) for r in rows]
ys = [math.log(r[4]) for r in rows]
mx, my = sum(xs)/len(xs), sum(ys)/len(ys)
slope = sum((a-mx)*(b-my) for a,b in zip(xs,ys))/sum((a-mx)**2 for a in xs)
print(f"fitted exponent on p: {slope:.4f}  (target for 1/6: 0.1667; birthday 0.5)")
