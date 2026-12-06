#!/usr/bin/env python3
"""Saddle rows of the bilinear lift: how large is the excess and how does it scale in b?

Row (coarse regime, symmetric, free bits at the top):
    x = 2^m X - k,  y = 2^m Y - k,   X, Y in [1, 2^dx],
    x_f = y_f = 2^m - k (the bits below m), free bits [m, m + dx), m + dx = b,
    d = 2 dx = b/2 + l, pattern = low l bits of z = x*y mod p.

Because m >= l, x*y ≡ k^2 (mod 2^l) on the whole cube, so with q = floor(x*y/p)

    z ≡ k^2 - q p   (mod 2^l):   the pattern is a function of q mod 2^l.

With N = 2^l p and coefficients reduced mod N the lift

    E(X,Y) = g XY - a X - a Y + k^2,   g = 2^{2m} mod N,  a = 2^m k mod N,

satisfies E ≡ x*y (mod N), hence  pattern = c  <=>  E mod N in [r p, (r+1) p),
r = (k^2 - c) p^{-1} mod 2^l.  E has a critical point at (a/g, a/g).  When g is small the
critical point lies inside the cube and the class that contains the critical value gets about

    sum_X min(2^dx, (p/g) / |X - a/g|)

points (a hyperbolic region around the critical point).  For p = 2^b - c with m + dx = b one
has g = 2^{b/2 - l} c, p/g = 2^d / c, a/g = k 2^dx / c, and the law

    excess ≈ l + 1 + log2(1 + ln c) - log2 c          (excess = log2(max fibre / 2^{b/2}))

is predicted for k ≈ c/2.  Everything below is exact integer arithmetic except the two
predictions, which are marked as such.

Outputs one line per (b, c, l): the exact maximum fibre, the class it falls on, the class of
the critical value, the exact count in the critical-value strip, the continuum prediction and
the law.
"""
import sys, time, math
import numpy as np

DEF_PRIMES = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37]


def is_prime(n):
    if n < 2:
        return False
    for sp in DEF_PRIMES:
        if n % sp == 0:
            return n == sp
    d, r = n - 1, 0
    while d % 2 == 0:
        d //= 2
        r += 1
    for a in DEF_PRIMES:
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(r - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def first_prime_c(b, c0):
    """smallest odd c >= c0 with 2^b - c prime."""
    c = c0 if c0 % 2 == 1 else c0 + 1
    while not is_prime((1 << b) - c):
        c += 2
    return c


def ceildiv(x, s):
    """ceil(x / s) for s > 0."""
    return -((-x) // s)


def strip_count(dx, g, a, c0, lo, hi):
    """#{(X,Y) in [1,2^dx]^2 : lo <= g*X*Y - a*X - a*Y + c0 < hi}  (exact)."""
    cnt, top = 0, 1 << dx
    for X in range(1, top + 1):
        s = g * X - a
        i = c0 - a * X
        if s == 0:
            if lo <= i < hi:
                cnt += top
            continue
        if s > 0:
            ylo, yhi = ceildiv(lo - i, s), ceildiv(hi - i, s)
        else:
            t = -s
            ylo, yhi = (i - hi) // t + 1, (i - lo) // t
            yhi += 1
        ylo, yhi = max(ylo, 1), min(yhi, top + 1)
        if yhi > ylo:
            cnt += yhi - ylo
    return cnt


def row(b, p, l, k):
    d = b // 2 + l
    assert d % 2 == 0
    dx = d // 2
    m = b - dx
    N = (1 << l) * p
    g = pow(2, 2 * m, N)
    a = pow(2, m, N) * k % N
    c0 = k * k % N
    # critical value E0 = c0 - a^2/g as an exact rational: E0 = (c0*g - a^2)/g
    num = c0 * g - a * a
    # class of the critical value: r = floor(E0/p) mod 2^l, strip index j = floor(E0/N)
    # (python's // is exact floor division, also for negative numerators)
    j0 = num // (g * N)
    r0 = num // (g * p) - j0 * (1 << l)
    assert 0 <= r0 < (1 << l)
    lo = r0 * p + j0 * N
    hi = lo + p
    saddle_pat = (k * k - r0 * p) % (1 << l)
    strip = strip_count(dx, g, a, c0, lo, hi)
    X0 = a / g
    J = p / g
    cont = sum(min(1 << dx, J / max(abs(X - X0), 0.5)) for X in range(1, (1 << dx) + 1))
    return dict(d=d, dx=dx, m=m, g=g, X0=X0, J=J, saddle_pat=saddle_pat, strip=strip,
                cont=cont, strip_lo=lo, strip_hi=hi, N=N, r0=r0)


def exact(b, p, l, k):
    """exact pattern histogram of the row (k on both operands)."""
    d = b // 2 + l
    dx = d // 2
    m = b - dx
    gp = pow(2, 2 * m, p)
    ap = pow(2, m, p) * k % p
    Yv = np.arange(1, (1 << dx) + 1, dtype=np.int64)
    hist = np.zeros(1 << l, dtype=np.int64)
    step = max(1, (1 << 20) // (1 << dx))
    for X0 in range(1, (1 << dx) + 1, step):
        Xs = np.arange(X0, min(X0 + step, (1 << dx) + 1), dtype=np.int64)
        A = (gp * Xs - ap) % p
        B = (k * k - ap * Xs) % p
        Z = (A[None, :] * Yv[:, None] + B[None, :]) % p
        hist += np.bincount((Z & ((1 << l) - 1)).ravel(), minlength=1 << l)
    return hist


def run(b, p, l, label):
    c = (1 << b) - p
    d = b // 2 + l
    if d % 2 or d > 26:
        return None
    dx = d // 2
    m = b - dx
    if m < l:
        return None
    # target k: critical point at X0 = a/g ~ 2^(dx-1), a = 2^m k mod N (for p = 2^b - c this is k ~ c/2);
    # take the best of k in [target-3, target+3] by the (cheap) exact strip count
    gN = pow(2, 2 * m, (1 << l) * p)
    kt = max(1, round(gN * (1 << (dx - 1)) / (1 << m)))
    best = None
    for k in range(max(1, kt - 3), kt + 4):
        if k >= (1 << m):
            continue
        info = row(b, p, l, k)
        if best is None or info["strip"] > best[1]["strip"]:
            best = (k, info)
    if best is None:
        return None
    k, info = best
    t0 = time.time()
    hist = exact(b, p, l, k)
    mx = int(hist.max())
    arg = int(hist.argmax())
    ex = math.log2(mx / 2 ** (b / 2))
    law = l + 1 + math.log2(1 + math.log(c)) - math.log2(c)
    gfac = info["g"] / (2 ** (2 * m - b)) if 2 * m >= b else float('nan')
    print(f"{label:>10} b={b:2d} c={c:<8d} l={l:2d} d={d:2d} dx={dx:2d} m={m:2d} k={k:<5d} "
          f"g={info['g']:<12d} g/2^(2m-b)={gfac:8.3f} X0={info['X0']:9.2f} p/g={info['J']:12.1f} | "
          f"max={mx:<10d} e={ex:6.3f} arg={arg:5d} saddle_pat={info['saddle_pat']:5d} "
          f"strip={info['strip']:<10d} cont={info['cont']:12.1f} law={law:6.3f} "
          f"fibre(saddle)={int(hist[info['saddle_pat']]):<10d} ({time.time()-t0:.1f}s)")
    sys.stdout.flush()
    return ex


if __name__ == "__main__":
    print("excess e = log2(max fibre / 2^(b/2));  law = l + 1 + log2(1 + ln c) - log2 c  (top free bits, k ~ c/2)")
    for b in [20, 24, 28, 31, 32]:
        cands = [("mersenne", 1), ("c=3", 3), ("c=15", 15), ("c=17", 17), ("c=65", 65), ("c=257", 257)]
        if b % 8 == 0:
            cands.append(("c~2^(b/8)", first_prime_c(b, (1 << (b // 8)) + 1)))
        if b % 4 == 0:
            cands.append(("c~2^(b/4)", first_prime_c(b, (1 << (b // 4)) + 1)))
        cands.append(("random", first_prime_c(b, (1 << (b - 2)) + 1)))
        for label, c in cands:
            p = (1 << b) - c
            if not is_prime(p):
                continue
            if b % 2 == 0:
                ls = sorted(set(x for x in [4, b // 4, b // 2 - 2, b // 2] if x % 2 == 0))
            else:
                ls = [5, 7, 9, 11]
            for l in ls:
                run(b, p, l, label)
