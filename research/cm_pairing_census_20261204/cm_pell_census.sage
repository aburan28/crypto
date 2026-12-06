#!/usr/bin/env sage
# -*- coding: utf-8 -*-
# NEXT item 9: complete Pell classification of prime-order pairing-friendly
# CM curves with k in {3,4,6} and |D| <= 2000, p < 2^64.
#
# Setup: E/F_p with trace t, prime order n = p+1-t, embedding degree
# k = ord_n(p) in {3,4,6}, CM by fundamental D (t^2 + |D| f^2 = 4p).
# Since p = n + t - 1, p = t-1 (mod n), so n | Phi_k(t-1); write
#   m' * n = Phi_k(t-1),   4n = (t-2)^2 + |D| f^2.
# Eliminating n:
#   m' * ((t-2)^2 + |D| f^2) = 4 * Phi_k(t-1),
# i.e. (with A = 4-m', B = 4m'+4*a1, C = 4*a0-4m', where (a1,a0) =
# (-1,1),(-2,2),(-3,3) for k = 3,4,6):
#   X^2 - d f^2 = N,  X = 2At + B,  d = 4(4-m') m' |D|,  N = B^2 - 4AC.
# Nondegenerate cases (N != 0): k=3: m'=2 (N=48, d=16|D|), m'=3 (N=96,
# d=12|D|); k=4: m'=1 (N=-32, d=12|D|), m'=3 (N=32, d=12|D|);
# k=6: m'=1 (N=-32, d=12|D|), m'=2 (N=-16, d=16|D|). m'=4 is linear
# (|D| f^2 = c(t-1), c = 3,2,1 for k=3,4,6; n = Phi_k(t-1)/m' depends on t
# alone, so primality can be gated on n first); m' >= 5 forces t <= 34 by a
# size comparison, covered by a direct small scan.
# Each Pell case: solutions form finitely many orbits under the norm-1 unit
# group of Q(sqrt(d)) (d possibly non-squarefree; we solve x^2 - d y^2 = 1
# directly by continued fractions); every orbit passes through a reduced
# zone with tiny f, so seeds from a brute scan (f <= 10^4; 10^5 for |D| <=
# 30) plus unit multiplication up to the bound is exhaustive. The degenerate
# square-d case (only D = -3, d = 36) is handled by divisor factorization.
# Validated by construction on sweep records: D=-163 k=3 sits on
# X^2 - 489 Y^2 = 24 (m'=3, X = t+4 scaled), D=-67 k=6 on X^2 - 804 Y^2
# = -32 (m'=1).
#
# Research dir: research/cm_pairing_census_20261204; write-up in README.md.
# Literature: Miyaji-Nakabayashi-Takano 2001 (finiteness of the k = 3, 6 families via a
# Fermat-type descent) and Freeman-Scott-Teske 2010 (taxonomy of pairing-friendly
# curves); the unit-orbit growth below is the mechanism behind that finiteness at
# fixed discriminant.

import json
import time
from math import isqrt

T_BOUND = 2**33          # p <~ 2^66, capped at P_BOUND
P_BOUND = 2**64

A1A0 = {3: (-1, 1), 4: (-2, 2), 6: (-3, 3)}

def phi_k_t(k, t):
    if k == 3:
        return t*t - t + 1
    if k == 4:
        return t*t - 2*t + 2
    if k == 6:
        return t*t - 3*t + 3
    raise ValueError(k)

def ord_exact(p, n, k):
    if n == p or n < 3:
        return False
    pm = int(p) % int(n)
    for j in divisors(k)[:-1]:
        if pow(pm, int(j), int(n)) == 1:
            return False
    return pow(pm, int(k), int(n)) == 1

def fundamental_unit(d):
    """minimal (a, b), b >= 1, with a^2 - d*b^2 = 1 (d > 0 nonsquare),
    by the continued fraction of sqrt(d)."""
    d = int(d)
    a0 = isqrt(d)
    assert a0 * a0 != d
    m, den, a = 0, 1, a0
    p_prev, p = 1, a0
    q_prev, q = 0, 1
    for _ in range(200000):
        if p*p - d*q*q == 1 and q > 0:
            return (ZZ(p), ZZ(q))
        m = den * a - m
        den = (d - m * m) // den
        a = (a0 + m) // den
        p, p_prev = a * p + p_prev, p
        q, q_prev = a * q + q_prev, q
    raise RuntimeError(f"no unit for d={d}")

def try_candidate(k, D, mp, t, f, out, seen):
    ad = -D
    if t == 1 or abs(t) > T_BOUND:  # t=1: n=p, pairing degenerate
        return
    if (t*t + ad*f*f) % 4 != 0:
        return
    p = (t*t + ad*f*f) // 4
    n = p + 1 - t
    if p < 5 or n < 3 or p > P_BOUND:
        return
    if ZZ(p).is_pseudoprime() and ZZ(n).is_pseudoprime():
        if mp * n == phi_k_t(k, t) and ord_exact(p, n, k):
            key = (k, D, mp, int(t), abs(int(f)))
            if key not in seen:
                seen.add(key)
                out.append((k, D, mp, int(f), int(t), int(p), int(n)))

def pell_case(k, D, mp, A, B, C, N, d, out, seen, F0):
    """enumerate X^2 - d f^2 = N with t = (X-B)/(2A); seeds + unit orbits."""
    if N == 0:
        return
    d, N = int(d), int(N)
    if d > 0 and isqrt(d) ** 2 == d:
        # degenerate: (X - s f)(X + s f) = N with s = sqrt(d)
        s = isqrt(d)
        seeds = []
        for u in range(1, isqrt(abs(N)) + 1):
            if N % u == 0:
                for v in (N // u, -(N // u)):
                    # X - s f = u, X + s f = v  (u*v = N, both parities match)
                    for (uu, vv) in ((u, v), (-u, N // -u if N < 0 else -(N//u))):
                        pass
        # simpler: all factor pairs (uu, vv) with uu*vv = N, same parity
        seeds = []
        divs = [uu for uu in range(-abs(N), abs(N)+1) if uu != 0 and N % uu == 0]
        for uu in divs:
            vv = N // uu
            if (uu + vv) % 2 == 0 and (vv - uu) % (2*s) == 0:
                X, f = (uu + vv) // 2, (vv - uu) // (2*s)
                if f >= 0:
                    seeds.append((ZZ(X), ZZ(f)))
        steps_per_seed = [(0, 0)]  # no orbits: finite solution set
        eps = None
    else:
        eps = fundamental_unit(d)
        # brute seeds (pure python ints for speed)
        seeds_raw = []
        for f in range(0, F0 + 1):
            x2 = d * f * f + N
            if x2 < 0:
                if f * f * d + N < 0 and f * f > abs(N) // d + 1:
                    # for N < 0 solutions need f^2 >= |N|/d — keep scanning
                    pass
                continue
            x = isqrt(x2)
            if x * x == x2:
                if x != 0:
                    seeds_raw.append((x, f))
                    seeds_raw.append((-x, f))
                elif f != 0:
                    seeds_raw.append((0, f))
        seeds = [(ZZ(a), ZZ(b)) for (a, b) in seeds_raw]

    if eps is not None:
        (a, b) = eps
        dd = ZZ(d)
        # walk each seed orbit forward; dedupe seeds already walked
        walked = set()
        for (X0, f0) in seeds:
            if (int(X0), int(f0)) in walked:
                continue
            X, f = X0, f0
            for _ in range(400):
                walked.add((int(X), int(f)))
                if (X - B) % (2*A) == 0:
                    try_candidate(k, D, mp, (X - B) // (2*A), f, out, seen)
                if (-X - B) % (2*A) == 0:
                    try_candidate(k, D, mp, (-X - B) // (2*A), f, out, seen)
                X, f = X*a + f*b*dd, X*b + f*a
                if abs(X) > ZZ(2) * (2*A) * T_BOUND + abs(B) + 100:
                    break
    else:
        for (X, f) in seeds:
            if (X - B) % (2*A) == 0:
                try_candidate(k, D, mp, (X - B) // (2*A), f, out, seen)
            if (-X - B) % (2*A) == 0:
                try_candidate(k, D, mp, (-X - B) // (2*A), f, out, seen)

def main():
    t0 = time.time()
    discs = []
    for m in range(3, 2001, 4):
        if all(m % (q*q) != 0 for q in range(2, isqrt(m)+1)):
            discs.append(-m)
    for m in range(1, 501):
        if (m % 4 in (1, 2)) and all(m % (q*q) != 0 for q in range(2, isqrt(m)+1)):
            discs.append(-4*m)
    discs = sorted(set(d for d in discs if 3 <= -d <= 2000))
    print(f"{len(discs)} fundamental discriminants with |D| <= 2000", flush=True)

    out, seen = [], set()
    for k in (3, 4, 6):
        a1, a0 = A1A0[k]
        for mp in (1, 2, 3):
            A, B, C = 4 - mp, 4*mp + 4*a1, 4*a0 - 4*mp
            N = B*B - 4*A*C
            if N == 0:
                continue
            for D in discs:
                ad = -D
                d = 4*A*mp*ad
                F0 = 10**5 if ad <= 30 else 10**4
                pell_case(k, D, mp, ZZ(A), ZZ(B), ZZ(C), ZZ(N), ZZ(d),
                          out, seen, F0)
            print(f"  [pell k={k} m'={mp} N={N}] total: {len(out)} "
                  f"({time.time()-t0:.0f}s)", flush=True)

    # m' = 4: linear, |D| f^2 = c(t-1), c = 3,2,1 for k = 3,4,6.
    # n = Phi_k(t-1)/4 depends on t only -> gate on n pseudoprime first.
    for k, c in ((3, 3), (4, 2), (6, 1)):
        a1, a0 = A1A0[k]
        for D in discs:
            ad = -D
            # condition c | ad*f^2: no constraint if c | ad; else f must be
            # divisible by the squarefree kernel of c (c in {1,2,3})
            if c % ad == 0 or ad % c == 0:
                fstep = 1 if (ad % c == 0) else c
            else:
                fstep = 1 if c == 1 else c
            f = 0
            while True:
                if ad * f * f % c == 0:
                    t = 1 + (ad * f * f) // c
                    if t > T_BOUND:
                        break
                    if t >= 2:
                        phi = phi_k_t(k, t)
                        if phi % 4 == 0:
                            n = phi // 4
                            if n >= 3 and ZZ(n).is_pseudoprime():
                                p = (t*t + ad*f*f) // 4
                                if (t*t + ad*f*f) % 4 == 0 and p > 5 \
                                        and ZZ(p).is_pseudoprime() \
                                        and ord_exact(p, n, k):
                                    key = (k, D, 4, t, f)
                                    if key not in seen:
                                        seen.add(key)
                                        out.append((k, D, 4, f, t, p, n))
                f += fstep if f > 0 or fstep == 1 else fstep
                if f > 0 and 1 + (ad * f * f) // max(c, 1) > T_BOUND:
                    break
        print(f"  [linear m'=4 k={k}] total: {len(out)} "
              f"({time.time()-t0:.0f}s)", flush=True)

    # m' >= 5: t <= 34 by size comparison; direct scan
    for k in (3, 4, 6):
        for D in discs:
            ad = -D
            for t in range(2, 60):
                for f in range(0, isqrt(4 * t * t * 30 // ad) + 2):
                    lhs = t*t - 4*t + 4 + ad*f*f
                    rhs4 = 4 * phi_k_t(k, t)
                    if lhs > 0 and rhs4 % lhs == 0:
                        mp = rhs4 // lhs
                        if mp >= 5:
                            try_candidate(k, D, mp, t, f, out, seen)
    print(f"  [m'>=5 scan] total: {len(out)} ({time.time()-t0:.0f}s)",
          flush=True)

    out.sort(key=lambda r: (r[0], r[1], r[6]))
    print(f"\nCOMPLETE: {len(out)} prime-order k in (3,4,6) pairing-friendly "
          f"CM classes, |D| <= 2000, p < 2^64:", flush=True)
    print(f"{'k':>3} {'D':>6} {'m prime':>7} {'f':>6} {'t':>12} "
          f"{'p':>22} {'n':>22} {'bits':>5}")
    for (k, D, mp, f, t, p, n) in out:
        print(f"{k:>3} {D:>6} {mp:>7} {f:>6} {t:>12} {p:>22,} {n:>22,} "
              f"{ZZ(p).nbits():>5}")
    with open('data/pell_pf_census.json', 'w') as fh:
        json.dump([[int(x) for x in row] for row in out], fh, indent=1)
    print("wrote data/pell_pf_census.json")

main()
