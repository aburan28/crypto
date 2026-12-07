#!/usr/bin/env python3
"""Few-wraps rows just above d = 3b/4: does the fibre exceed the uniform budget 2^(3b/4)?

Row family.  Free bits of x in one block [k, k+dx) and of y in [k, k+dy), 2k >= l, so a frozen
part has the form  x_f = s + J 2^(k+dx)  (s = the frozen bits below k, J = those above).
For x to be congruent to -a0 (mod p) with 0 <= a0 < 2^(k+dx) one needs  x_f = p - a0, and for
the integer product  x' y'  (x' = a0 - 2^k u', y' = b0 - 2^k v') to be constant mod 2^l
wherever q = floor(x y / p) = 0, one needs  a0 = b0 = 0 (mod 2^(l-k)), i.e. s = p (mod 2^(l-k)).
So per operand there are at most 2^(2k-l) choices of s and a few of J: a handful of rows.

On such a row the q = 0 strip carries one pattern; its continuum size is
    (p / 2^(2k)) * (1 + ln(2^(2k + d) / p)) = 2^(b-l) (1 + ln 2^(d - b + l)),
i.e. for l = b/4 + delta and 2k = l:  2^(3b/4 - delta) (1 + 1.39 delta): 19 % above the budget
2^(3b/4) at delta = 1, 5 % below at delta = 2.  Checked here exactly for every row of the family.
"""
import sys, math, time
import numpy as np
from saddle import is_prime


def frozen_parts(b, p, k, dq, l):
    """all x_f = s + J 2^(k+dq) with s < 2^k, s = p (mod 2^(l-k)) (if l > k), x_f + 2^(k+dq) <= 2^b,
    and x_f = p - a0 with 0 <= a0 < 2^(k+dq), a0 = 0 (mod 2^(l-k)).  (If l <= k the congruence
    on s is vacuous: then every product x' y' is 0 (mod 2^l).)"""
    out = []
    step = 1 << max(l - k, 0)
    for s in range(p % step, 1 << k, step):
        lo = max(0, (p - (1 << (k + dq)) - s + (1 << (k + dq)) - 1) >> (k + dq))
        hi = ((1 << b) - (1 << (k + dq)) - s) >> (k + dq)
        for J in range(lo, hi + 1):
            xf = s + (J << (k + dq))
            a0 = p - xf
            if 0 <= a0 < (1 << (k + dq)):
                out.append((xf, a0))
    return out


def subsample(xs, cap, seed=12345):
    if len(xs) <= cap:
        return xs
    rng = np.random.default_rng(seed)
    idx = sorted(set(rng.choice(len(xs), cap, replace=False).tolist()))
    return [xs[i] for i in idx]


def run(b, c, l, k, cap):
    p = (1 << b) - c
    assert is_prime(p)
    d = b // 2 + l
    dx, dy = (d + 1) // 2, d // 2
    assert 2 * k >= l and k + dx <= b
    delta = l - b / 4
    budget = 2 ** (b // 2 + b // 4)
    fx, fy = frozen_parts(b, p, k, dx, l), frozen_parts(b, p, k, dy, l)
    if not fx or not fy:
        print(f"b={b} c={c} l={l} d={d} k={k} delta={delta:+.1f} family EMPTY (rows {len(fx)}x{len(fy)})")
        return
    sx, sy = subsample(fx, cap), subsample(fy, cap)
    us = np.arange(1 << dx, dtype=np.int64) << k
    vs = np.arange(1 << dy, dtype=np.int64) << k
    best = (0, None, None)
    t0 = time.time()
    half = p // 2
    for xf, _ in sx:
        # centred residues: |x| <= p/2, so x*y < 2^62 fits int64 (the b = 32 lines of the first
        # run overflowed int64 and were wrong; b <= 28 was not affected)
        xp = (xf + us) % p
        xp = np.where(xp > half, xp - p, xp)
        for yf, _ in sy:
            yp = (yf + vs) % p
            yp = np.where(yp > half, yp - p, yp)
            z = (xp[:, None] * yp[None, :]) % p
            hist = np.bincount((z & ((1 << l) - 1)).ravel(), minlength=1 << l)
            m = int(hist.max())
            if m > best[0]:
                best = (m, xf, yf)
    mx, xf, yf = best
    pred = 2 ** (b - l) * (1 + math.log(2 ** (d - b + l)))
    print(f"b={b} c={c} l={l} d={d} k={k} delta={delta:+.1f} rows={len(fx)}x{len(fy)} sampled={len(sx)}x{len(sy)} | "
          f"max={mx} at (x_f,y_f)=({xf},{yf}) "
          f"e_uniform={math.log2(mx / budget):+.3f} (vs 2^(3b/4)={budget})  "
          f"e_lemma={math.log2(mx / 2 ** (b // 2)):+.3f} (vs 2^(b/2))  continuum={pred:.0f} ({pred / budget:.3f} x budget)  "
          f"({time.time() - t0:.0f}s)")
    sys.stdout.flush()


if __name__ == "__main__":
    from saddle import first_prime_c
    print("few-wraps rows: x_f = p - a0, a0 = 0 (mod 2^(l-k)), free bits [k, k+d/2) touching the top; pattern = low l bits")
    print("budget = 2^(b/2 + b/4): the uniform fibre bound the lossless chain needs (eps = b/4, 4 eps <= b)")
    for b in (20, 24, 28, 32):
        cr = first_prime_c(b, (5 << (b - 4)) | 1)
        cn = 3 if is_prime((1 << b) - 3) else first_prime_c(b, 3)
        for c, tag in ((cn, "near  "), (cr, "random")):
            for delta in (0, 1, 2, 3):
                l = b // 4 + delta
                print(f"[{tag}]", end=" ")
                run(b, c, l, (l + 1) // 2, cap=64 if b <= 24 else (16 if b <= 28 else 4))
    print()
    print("centred a0: primes with p = 2^b - c, c = 2^(k+dx-1) + 1 (mod 2^(k+dx)), so that a0 ~ 2^(k+dx-1):")
    print("the q = 0 strip then covers the first and the third quadrant (x = -x' twice).")
    for b in (20, 24, 28, 32):
        for delta in (0, 1, 2, 3):
            l = b // 4 + delta
            k = (l + 1) // 2
            dx = (b // 2 + l + 1) // 2
            mod = 1 << (k + dx)
            c = (mod >> 1) + 1
            while not is_prime((1 << b) - c):
                c += mod
            print("[centred]", end=" ")
            run(b, c, l, k, cap=16 if b <= 28 else 4)
