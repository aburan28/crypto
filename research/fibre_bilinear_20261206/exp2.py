#!/usr/bin/env python3
"""Structure of the largest fibres of the no-concentration lemma (fixed).

Cube: x = x_f + u, y = y_f + v; u runs over the free x-bits Fx, v over Fy.
z = x*y mod p; pattern = bits of z on ZA.  Fibre(c) = #{(u,v): pattern = c}.
Excess = log2(max_c Fibre(c) / 2^(d - l)).  Exhaustive over all frozen
assignments (rows) for each configuration.  Rows are classified:
  D1     : x_f = 0 or y_f = 0 (the product vanishes on the cube)
  D2     : integer product on the cube (x_max*y_max < p)
  D2q    : constant quotient on the cube
  small  : |x mod +-p| or |y mod +-p| < 2^7  (a small multiplier mod p)
  round  : 2-adic valuation of x_f or y_f >= 4, or of the distance to 2^b
  generic: none of the above
"""
import sys, time
import numpy as np

def v2(n):
    n = abs(int(n))
    return (n & -n).bit_length() - 1 if n else 99

def centred(a, p, b):
    """a mod p, centred, for a in [0, 2^b)."""
    r = a % p
    return r - p if r > p // 2 else r

def classify(xf, yf, umax, vmax, p, b):
    tags = []
    if xf == 0 or yf == 0:
        tags.append("D1")
    if (xf + umax) * (yf + vmax) < p:
        tags.append("D2")
    q0 = (xf * yf) // p
    q1 = ((xf + umax) * (yf + vmax)) // p
    if q0 == q1:
        tags.append("D2q")
    S = 1 << 7
    cx, cy = centred(xf, p, b), centred(yf, p, b)
    if abs(cx) < S or abs(cy) < S:
        tags.append("small")
    if min(v2(xf), v2(yf), v2(centred(xf, p, b)), v2(centred(yf, p, b))) >= 4 \
            or v2((1 << b) - xf) >= 6 or v2((1 << b) - yf) >= 6:
        tags.append("round")
    return tags or ["generic"]

def run(b, p, Fx, Fy, ZA, topk=5, label=""):
    dx, dy, l = len(Fx), len(Fy), len(ZA)
    d = dx + dy
    us = np.array([sum(((i >> k) & 1) << Fx[k] for k in range(dx)) for i in range(1 << dx)], dtype=np.int64)
    vs = np.array([sum(((i >> k) & 1) << Fy[k] for k in range(dy)) for i in range(1 << dy)], dtype=np.int64)
    umax, vmax = int(us.max()), int(vs.max())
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
    best_all, best_gen = [], []
    max_all = max_gen = 0
    rowmax = np.zeros(nxf, dtype=np.int64)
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
        m = cnt.max(axis=1)
        rowmax = np.maximum(rowmax, m)
        for i in np.argsort(-m)[:topk]:
            best_all.append((int(m[i]), int(cnt[i].argmax()), int(xf_vals[i]), int(yf_vals[yi])))
        best_all.sort(key=lambda t: -t[0]); best_all = best_all[:topk]
    max_all = int(rowmax.max())
    # classify every row (cheap, on the frozen parts) and take the generic maximum
    generic_max = 0
    t1 = time.time()
    tags_all = {}
    for yi in range(nyf):
        yf = int(yf_vals[yi])
        for i in range(nxf):
            xf = int(xf_vals[i])
            if rowmax[i] <= generic_max:
                continue
            tg = classify(xf, yf, umax, vmax, p, b)
            if tg == ["generic"]:
                generic_max = int(rowmax[i])
    ea = np.log2(max_all / 2 ** (d - l))
    eg = np.log2(generic_max / 2 ** (d - l)) if generic_max else float('nan')
    print(f"[{label}] p={p} Fx={Fx} Fy={Fy} ZA={ZA} d={d} l={l} rows={nxf*nyf} "
          f"max={max_all} ({ea:.3f} b)  generic_max={generic_max} ({eg:.3f} b)  ({time.time()-t0:.0f}s+{time.time()-t1:.0f}s)")
    for cnt, c, xf, yf in best_all[:topk]:
        print(f"    fibre={cnt} c={c:0{l}b} x_f={xf} y_f={yf} {classify(xf, yf, umax, vmax, p, b)} "
              f"x~p:{centred(xf,p,b)} y~p:{centred(yf,p,b)}")
    sys.stdout.flush()
    return ea, eg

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
