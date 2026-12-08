#!/usr/bin/env python3
"""Exhaustive fibre maxima at b = 16, classified by the coefficients of the bilinear lift.

The classes of exp2.py were ad hoc (|x mod +-p| < 2^7, 2-adic valuations) and the `round` tag
was vacuous whenever the free bits are the low ones.  Here every frozen row (x_f, y_f) of a
configuration is classified by the three quantities that the hand analysis of exp2.out showed
to govern the excess (README of this directory):

  D1    x_f = 0 or y_f = 0 (mod p): z = 0 on the cube.
  D2    x*y < p on the cube (integer product).
  fw    few wraps: the product's range on the cube is below 2^(l+1) * p, so a pattern class
        is at most two strips wide and the hyperbolic tail of the q = 0 strip is not averaged out.
  sm    small multiplier: some x of the cube (or some y) is < 2^(b-l) in absolute value mod p:
        the rows of that operand have an arithmetic progression of z-values with a tiny step.
  cf    carry-free / saddle: all free bits at positions >= l, the lift E = g*uv - a*u - b*v + c0
        (coefficients mod 2^l p, g = 2^(kx+ky) mod 2^l p) has p/g >= 2 and its critical point
        (a/g, b/g) inside the cube, with predicted count 2*(p/g)*(1 + ln(max(1, 2^d/(p/g))))
        at least 2^(b/2) * sqrt(2).
  generic  none of the above.

For every configuration and class: number of rows, maximum fibre, excess over 2^(b/2).
Exhaustive over all frozen rows.  Compare with exp2.py's `generic_max`.
"""
import sys, time
import numpy as np


def classify(xf, yf, umax, vmax, p, b, l, kx, ky, dx, dy, d):
    tags = []
    if xf % p == 0 or yf % p == 0:
        tags.append("D1")
    hi = (xf + umax) * (yf + vmax)
    if hi < p:
        tags.append("D2")
    W = (hi - xf * yf) / p
    if W < 2 ** (l + 1):
        tags.append("fw")
    S = 1 << (b - l)
    for f, m in ((xf, umax), (yf, vmax)):
        lo_r, hi_r = f % p, (f + m) % p
        if (f // p == (f + m) // p):
            if lo_r < S or hi_r > p - S:
                tags.append("sm")
        else:  # the cube crosses p
            tags.append("sm")
    if kx >= l and ky >= l and W >= 2 ** (l + 1):
        N = (1 << l) * p
        g = pow(2, kx + ky, N)
        a = pow(2, kx, N) * yf % N
        bb = pow(2, ky, N) * xf % N
        a = a - N if a > N // 2 else a
        bb = bb - N if bb > N // 2 else bb
        J = p / g
        if J >= 2:
            X0, Y0 = a / g, bb / g
            if -0.5 <= X0 <= (1 << dx) + 0.5 and -0.5 <= Y0 <= (1 << dy) + 0.5:
                pred = 2 * J * (1 + np.log(max(1.0, (1 << d) / J)))
                if pred >= 2 ** (b / 2) * 2 ** 0.5:
                    tags.append("cf")
    return tags or ["generic"]


def run(b, p, Fx, Fy, ZA, topk=3, label=""):
    dx, dy, l = len(Fx), len(Fy), len(ZA)
    d = dx + dy
    us = np.array([sum(((i >> k) & 1) << Fx[k] for k in range(dx)) for i in range(1 << dx)], dtype=np.int64)
    vs = np.array([sum(((i >> k) & 1) << Fy[k] for k in range(dy)) for i in range(1 << dy)], dtype=np.int64)
    umax, vmax = int(us.max()), int(vs.max())
    kx, ky = min(Fx), min(Fy)
    frozenx = [i for i in range(b) if i not in Fx]
    frozeny = [i for i in range(b) if i not in Fy]
    nxf, nyf = 1 << len(frozenx), 1 << len(frozeny)
    xf_vals = np.zeros(nxf, dtype=np.int64)
    for i, pos in enumerate(frozenx):
        xf_vals |= ((np.arange(nxf, dtype=np.int64) >> i) & 1) << pos
    yf_vals = np.zeros(nyf, dtype=np.int64)
    for i, pos in enumerate(frozeny):
        yf_vals |= ((np.arange(nyf, dtype=np.int64) >> i) & 1) << pos
    X = xf_vals[:, None] + us[None, :]
    pairmax = np.zeros((nyf, nxf), dtype=np.int64)
    t0 = time.time()
    for yi in range(nyf):
        y = yf_vals[yi] + vs
        z = (X[:, :, None] * y[None, None, :]) % p
        pat = np.zeros_like(z)
        for idx, k in enumerate(ZA):
            pat |= ((z >> k) & 1) << idx
        pat = pat.reshape(nxf, 1 << d)
        off = (np.arange(nxf, dtype=np.int64) << l)[:, None]
        cnt = np.bincount((pat + off).ravel(), minlength=nxf * (1 << l)).reshape(nxf, 1 << l)
        pairmax[yi] = cnt.max(axis=1)
    t1 = time.time()
    stats, where = {}, {}
    for yi in range(nyf):
        yf = int(yf_vals[yi])
        for i in range(nxf):
            xf = int(xf_vals[i])
            m = int(pairmax[yi, i])
            tg = classify(xf, yf, umax, vmax, p, b, l, kx, ky, dx, dy, d)
            key = "+".join(tg)
            s = stats.setdefault(key, [0, 0])
            s[0] += 1
            if m > s[1]:
                s[1] = m
                where[key] = (xf, yf)
    print(f"[{label}] p={p} Fx={Fx if len(Fx) < 8 else (min(Fx), max(Fx))} Fy={len(Fy)} ZA={(min(ZA), max(ZA))} "
          f"d={d} l={l} rows={nxf*nyf} ({t1-t0:.0f}s+{time.time()-t1:.0f}s)")
    for key in sorted(stats, key=lambda k: -stats[k][1]):
        n, mx = stats[key]
        print(f"      {key:<22s} rows={n:<8d} max={mx:<7d} e={np.log2(mx / 2**(b/2)):6.3f} at (x_f,y_f)={where[key]}")
    sys.stdout.flush()


if __name__ == "__main__":
    b = 16
    p = int(sys.argv[1]) if len(sys.argv) > 1 else 65521
    print(f"== b={b} p={p} (2^{b} - {2**b - p})")
    run(b, p, list(range(6)), list(range(6)), list(range(4)), label="low-low, low z")
    run(b, p, list(range(6)), list(range(6)), list(range(12, 16)), label="low-low, high z")
    run(b, p, list(range(10)), list(range(2)), list(range(4)), label="x-heavy, low z")
    run(b, p, list(range(10)), list(range(2)), [3, 7, 11, 15], label="x-heavy, spread z")
    run(b, p, list(range(5, 11)), list(range(5, 11)), list(range(4)), label="mid free, low z")
    run(b, p, list(range(5, 11)), list(range(5, 11)), list(range(12, 16)), label="mid free, high z")
    run(b, p, list(range(8)), list(range(8)), list(range(8)), label="d=16 l=8 low")
    run(b, p, list(range(8)), list(range(8)), list(range(4, 12)), label="d=16 l=8 mid")
    run(b, p, list(range(8)), list(range(8)), list(range(8, 16)), label="d=16 l=8 high")
    run(b, p, list(range(10, 16)), list(range(10, 16)), list(range(4)), label="high free, low z")
    run(b, p, list(range(10, 16)), list(range(10, 16)), list(range(12, 16)), label="high free, high z")
