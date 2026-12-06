#!/usr/bin/env python3
"""Per-scale (prefix-cube) fibre excess — the dyadic-martingale route's
empirical premise (HNC_ROADMAP §3 route 2, item (b) of the session plan).

At each dyadic scale k, freeze the TOP k bits of both x and y (prefix
cube C = {(A·2^(b−k)+u, B·2^(b−k)+v)}), enumerate the low m = b−k free
bits per operand, and measure the excess

    e = log2(max_pattern_count) − (d − ℓ),   d = 2(b−k),

for the low ℓ z-bits of (xy mod p). The martingale route needs this
flat (noise-level) in k and b outside the degenerate families; the
degenerate cases are exactly the prefix cubes with A or B even at ℓ=1
(frozen low z-bit — the D2 parity mechanism applied at the carry scale).

Exact enumeration for d ≤ 22; the pattern histogram is exact.
"""
import json
import math
import random

def is_prime(n):
    if n < 2: return False
    for sp in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % sp == 0: return n == sp
    d, s = n-1, 0
    while d % 2 == 0: d//=2; s+=1
    for sp in (2,3,5,7,11,13,17,19,23,29,31,37):
        x = pow(sp,d,n)
        if x in (1,n-1): continue
        for _ in range(s-1):
            x = x*x%n
            if x == n-1: break
        else: return False
    return True

def prime_near(b, kind="random"):
    if kind == "mersenne":
        p = (1 << b) - 1
        return p if is_prime(p) else None
    rng = random.Random(b * 7919 + hash(kind) % 1000)
    while True:
        p = (1 << (b-1)) | rng.randrange(1 << (b-1)) | 3
        if p % 4 == 3 and is_prime(p): return p

def excess(p, b, k, ell, A, B, samples=None, rng=None):
    """Max-pattern excess on the prefix cube (A,B) at scale k, low ell z-bits.
    Exact enumeration of the 2^(2m) points; Monte-Carlo if samples given."""
    m = b - k
    d = 2 * m
    mask = (1 << ell) - 1
    counts = {}
    base_x = A << m
    base_y = B << m
    if samples is None:
        for u in range(1 << m):
            x = base_x | u
            for v in range(1 << m):
                z = (x * (base_y | v)) % p
                c = z & mask
                counts[c] = counts.get(c, 0) + 1
    else:
        for _ in range(samples):
            x = base_x | rng.randrange(1 << m)
            v = rng.randrange(1 << m)
            z = (x * (base_y | v)) % p
            c = z & mask
            counts[c] = counts.get(c, 0) + 1
    mx = max(counts.values())
    expected = (samples if samples else (1 << d)) / (1 << ell)
    e = math.log2(mx) - math.log2(expected)
    # degenerate flag: A or B even => parity mechanism (D2 at the carry scale)
    deg = (ell >= 1) and (A % 2 == 0 or B % 2 == 0)
    return e, deg

def main():
    rng = random.Random(20261206)
    out = {"rows": [], "note": "prefix-cube (top-bits-frozen) fibre excess; "
           "e = log2(max pattern count) - log2(expected); deg = A or B even "
           "(the l=1 parity mechanism)"}
    for b in (12, 16, 20, 24, 28, 31):
        p = prime_near(b)
        if p is None: continue
        for k in range(0, b):  # all dyadic scales
            m = b - k
            d = 2 * m
            if d > 22:
                # Monte-Carlo at large dimension
                for ell in (1, 2, 4, 8):
                    for A_parity, label in ((1, "oddAB"), (0, "even")):
                        worst = 0.0; n_deg = 0
                        for _ in range(20):
                            A = rng.randrange(1 << k) | A_parity if k > 0 else A_parity
                            B = rng.randrange(1 << k) | A_parity if k > 0 else A_parity
                            e, deg = excess(p, b, k, ell, A, B, samples=20000, rng=rng)
                            if deg: n_deg += 1
                            worst = max(worst, e)
                        out["rows"].append({"b": b, "p": p, "k": k, "d": d, "ell": ell,
                            "family": label, "max_e": worst, "mode": "mc", "n": 20})
                        print(f"b={b} k={k} d={d} l={ell} {label}: max e={worst:.3f} (mc)", flush=True)
            else:
                for ell in (1, 2, 4, 8):
                    if ell > d: continue
                    for A_parity, label in ((1, "oddAB"), (0, "even")):
                        worst = 0.0
                        for _ in range(6):
                            A = rng.randrange(1 << k) | A_parity if k > 0 else A_parity
                            B = rng.randrange(1 << k) | A_parity if k > 0 else A_parity
                            e, deg = excess(p, b, k, ell, A, B)
                            worst = max(worst, e)
                        out["rows"].append({"b": b, "p": p, "k": k, "d": d, "ell": ell,
                            "family": label, "max_e": worst, "mode": "exact", "n": 6})
                        print(f"b={b} k={k} d={d} l={ell} {label}: max e={worst:.3f} (exact)", flush=True)
    json.dump(out, open("prefix_scale.json", "w"), indent=1)
    print("done", flush=True)

if __name__ == "__main__":
    main()
