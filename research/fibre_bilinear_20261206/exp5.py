#!/usr/bin/env python3
"""Exhaustive fibre maxima at b = 16, with the families of the fibre excess and an envelope check.

All frozen rows (x_f, y_f) of the eleven configurations of exp2.py, for p = 65521 and p = 65267.
Every row is assigned to:

  D1   x_f = 0 or y_f = 0 (mod p): z = 0 on the cube.
  D2   x*y < p on the cube (integer product).
  sm   small multiplier: the whole cube of x (or of y) lies in [0, 2^(b-l)] or in
       [p - 2^(b-l), p): then z = s y mod p with a single small multiplier s, whose quotient
       drifts by s / p per step, so the cube stays in one pattern class (or two).
  dfw  few wraps after a common dyadic shift: for ONE k < b, with X = 2^k x over the cube (an
       arithmetic progression of spread R_x = 2^(k+kx) (2^dx - 1) starting at c_x = 2^k x_f
       mod +- p) and likewise Y,   (|c_x| + R_x)(|c_y| + R_y) < 2^(l+1) p,   so that few
       pattern strips fall on 2^(2k) x y mod p.  k = 0 is the plain few-wraps family.
  cf   the saddle envelope (coarse regime only: all free bits at positions >= l).  Along row u
       the z-values form an arithmetic progression with step g u + b (mod p), g = 2^(kx+ky)
       mod p, b = 2^(ky) x_f mod +- p.  It vanishes at u0 = -b/g (mod p); rows with
       |u - u0| < J / 2^dy (J = p / g) keep one quotient residue over their whole length, and
       consecutive rows keep the same class.  Envelope:  P_u(x_f) = sum_u min(2^dy, J/|u-u0|),
       the representative u0 nearest the cube; P_v(y_f) for columns at v0 = -a/g.  A row is
       `cf` when P = max(P_u, P_v) >= 2^(b/2); the check below is whether P >= actual max.
  generic  none of the above (so in the coarse regime: P < 2^(b/2)).

Check: for every `cf` row the ratio actual max / P; for every `generic` row the excess
e = log2(max / 2^(b/2)).

History.  exp2 used size thresholds (`round`, `small`): vacuous or too narrow.  exp3 tested
the critical point at +a/g of a lift reduced modulo 2^l p (wrong sign).  exp4's `dsm` flagged
every row.  Earlier exp5 versions required the critical point inside the cube in both
coordinates, or within a product-distance bound: the rows (1009, 1008) (fibre 821) and
(1015, 503) (809; u0 = 37.4, v0 = -2146) and (503, 503) (807; the step is 240 u - 8976
mod p) were then `generic` with 1.66 bits.  The saddle's location is modulo p; one
coordinate near the cube is enough.
"""
import sys, time
import numpy as np


def configs(b):
    """the eleven configurations of exp2.py"""
    return [
        (list(range(6)), list(range(6)), list(range(4)), "low-low, low z"),
        (list(range(6)), list(range(6)), list(range(12, 16)), "low-low, high z"),
        (list(range(10)), list(range(2)), list(range(4)), "x-heavy, low z"),
        (list(range(10)), list(range(2)), [3, 7, 11, 15], "x-heavy, spread z"),
        (list(range(5, 11)), list(range(5, 11)), list(range(4)), "mid free, low z"),
        (list(range(5, 11)), list(range(5, 11)), list(range(12, 16)), "mid free, high z"),
        (list(range(8)), list(range(8)), list(range(8)), "d=16 l=8 low"),
        (list(range(8)), list(range(8)), list(range(4, 12)), "d=16 l=8 mid"),
        (list(range(8)), list(range(8)), list(range(8, 16)), "d=16 l=8 high"),
        (list(range(10, 16)), list(range(10, 16)), list(range(4)), "high free, low z"),
        (list(range(10, 16)), list(range(10, 16)), list(range(12, 16)), "high free, high z"),
    ]


def run(b, p, Fx, Fy, ZA, label=""):
    dx, dy, l = len(Fx), len(Fy), len(ZA)
    d = dx + dy
    us = np.array([sum(((i >> k) & 1) << Fx[k] for k in range(dx)) for i in range(1 << dx)], dtype=np.int64)
    vs = np.array([sum(((i >> k) & 1) << Fy[k] for k in range(dy)) for i in range(1 << dy)], dtype=np.int64)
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

    # dfw, exact and per pair (one common shift)
    Rx, Ry = (1 << (kx + dx)) - (1 << kx), (1 << (ky + dy)) - (1 << ky)
    thr = 2 ** (l + 1) * p
    D = np.zeros((nyf, nxf), dtype=bool)
    for k in range(b):
        m = pow(2, k, p)
        if (m * Rx) < p // 2 and (m * Ry) < p // 2:
            cx = (m * xf_vals) % p
            cx = np.minimum(cx, p - cx) + m * Rx
            cy = (m * yf_vals) % p
            cy = np.minimum(cy, p - cy) + m * Ry
            D |= (cy[:, None] * cx[None, :]) < thr

    # small multiplier: the whole cube of x (or of y) within 2^(b-l) of 0 (mod p)
    S = 1 << (b - l)

    def small(f_vals, R):
        hi = f_vals + R
        return ((hi < p) & (hi <= S)) | (f_vals >= p - S)

    smx, smy = small(xf_vals, Rx), small(yf_vals, Ry)

    # the saddle envelope (coarse regime)
    half = 2 ** (b / 2)
    P = np.zeros((nyf, nxf))
    coarse = kx >= l and ky >= l
    if coarse:
        gp = pow(2, kx + ky, p)

        def cent(t):
            t = t % p
            return np.where(t > p // 2, t - p, t).astype(np.float64)

        def pred(mul, f_vals, length, other):
            J = p / gp
            t0 = -cent(mul * f_vals) / gp
            K = int(gp * length // p) + 1
            out = np.zeros(len(f_vals))
            for k in range(-K, K + 1):
                tk = t0 + k * J
                acc = np.zeros(len(f_vals))
                for w in range(length):
                    acc += np.minimum(float(1 << other), J / np.maximum(np.abs(w - tk), 0.5))
                out = np.maximum(out, acc)
            return out

        pu = pred(pow(2, ky, p), xf_vals, 1 << dx, dy)    # saddle u0 = -b/g per x_f
        pv = pred(pow(2, kx, p), yf_vals, 1 << dy, dx)    # saddle v0 = -a/g per y_f
        P = np.maximum(pu[None, :], pv[:, None])

    hi_x = xf_vals + Rx
    hi_y = yf_vals + Ry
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
    stats, where, worst = {}, {}, {}
    for yi in range(nyf):
        yf = int(yf_vals[yi])
        for i in range(nxf):
            xf = int(xf_vals[i])
            m = int(pairmax[yi, i])
            tags = []
            if xf % p == 0 or yf % p == 0:
                tags.append("D1")
            if hi_x[i] * hi_y[yi] < p:
                tags.append("D2")
            if smx[i] or smy[yi]:
                tags.append("sm")
            if D[yi, i]:
                tags.append("dfw")
            if coarse and P[yi, i] >= half:
                tags.append("cf")
            key = "+".join(tags) if tags else "generic"
            s = stats.setdefault(key, [0, 0])
            s[0] += 1
            if m > s[1]:
                s[1] = m
                where[key] = (xf, yf)
            if "cf" in tags:
                r = m / P[yi, i]
                if r > worst.get("cf", (0,))[0]:
                    worst["cf"] = (r, xf, yf, m, P[yi, i])
            elif key == "generic" and coarse:
                r = m / half
                if r > worst.get("generic", (0,))[0]:
                    worst["generic"] = (r, xf, yf, m, P[yi, i])
    print(f"[{label}] p={p} Fx={Fx if len(Fx) < 8 else (min(Fx), max(Fx))} Fy={len(Fy)} ZA={(min(ZA), max(ZA))} "
          f"d={d} l={l} rows={nxf*nyf} coarse={coarse} ({t1-t0:.0f}s+{time.time()-t1:.0f}s)")
    for key in sorted(stats, key=lambda k: -stats[k][1]):
        n, mx = stats[key]
        print(f"      {key:<16s} rows={n:<8d} max={mx:<7d} e={np.log2(mx / half):6.3f} at (x_f,y_f)={where[key]}")
    if "cf" in worst:
        r, xf, yf, m, pv_ = worst["cf"]
        print(f"      envelope check, cf rows: max (actual / P) = {r:.3f} at (x_f,y_f)=({xf},{yf}): actual {m}, P {pv_:.0f}")
    if "generic" in worst:
        r, xf, yf, m, pv_ = worst["generic"]
        print(f"      generic rows (coarse regime): max actual / 2^(b/2) = {r:.3f} at (x_f,y_f)=({xf},{yf}): "
              f"actual {m}, P {pv_:.0f}")
    sys.stdout.flush()


if __name__ == "__main__":
    b = 16
    p = int(sys.argv[1]) if len(sys.argv) > 1 else 65521
    only = set(int(t) for t in sys.argv[2].split(",")) if len(sys.argv) > 2 else None
    print(f"== b={b} p={p} (2^{b} - {2**b - p})")
    for i, (Fx, Fy, ZA, label) in enumerate(configs(b)):
        if only is None or i in only:
            run(b, p, Fx, Fy, ZA, label=label)
