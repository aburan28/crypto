#!/usr/bin/env python3
"""Exhaustive, deterministic census of interval-factor-base decompositions on
every prime-order isomorphism class y^2 = x^3 + Ax + B over F_p (j != 0,1728
via the k-family and its quadratic twist; j = 0, 1728 via all sextic/quartic
twists), for every target R != O.

F_B = {P in E : x(P) in [0, B)}.  D_m(R) = #{(P_1..P_m) in F_B^m : sum = R}
(ordered tuples), computed exactly by cyclic convolution of the indicator of
log_G(F_B) in Z/N (G a generator; N prime so E is cyclic).

Checks (Lemma 1 of README): for m = 2 and all R != O,
  |D_2(R) - (B/p)^2 (N-2)| <= 6 sqrt(p) (L^2 + 2 L),  L = 1 + ln p,
and records min_R D_m(R) (worst-case target), the uncovered fraction, and the
Poisson prediction exp(-lambda), lambda = |F_B|^m / N.  No randomness."""
import json, math, sys
import numpy as np

def legendre_table(p):
    chi = np.full(p, -1, dtype=np.int64); chi[0] = 0
    chi[(np.arange(1, p, dtype=np.int64) ** 2) % p] = 1
    return chi

def classes(p):
    chi = legendre_table(p); d = next(t for t in range(2, p) if chi[t] == -1)
    seen = set()
    for k in range(1, p):
        if (1728 * k) % p == 0: continue
        for A, B in ((3 * k % p, 2 * k % p), (3 * k * d * d % p, 2 * k * d ** 3 % p)):
            if (4 * A ** 3 + 27 * B * B) % p: seen.add((A, B))
    # j = 0 and j = 1728 twists
    for t in range(1, p):
        seen.add((0, t)); seen.add((t, 0))
    # dedupe j=0/1728 by isomorphism (u^4 A, u^6 B)
    reps, done = [], set()
    for A, B in sorted(seen):
        if (A, B) in done: continue
        reps.append((A, B))
        if A == 0 or B == 0:
            for u in range(1, p):
                done.add((A * pow(u, 4, p) % p, B * pow(u, 6, p) % p))
    return reps, chi

def order(p, A, B, chi):
    xs = np.arange(p, dtype=np.int64)
    return p + 1 + int(chi[(xs ** 3 + A * xs + B) % p].sum())

def is_prime(n):
    return n > 1 and all(n % q for q in range(2, int(n ** .5) + 1))

def add(P, Q, p, A):
    if P is None: return Q
    if Q is None: return P
    (x1, y1), (x2, y2) = P, Q
    if x1 == x2 and (y1 + y2) % p == 0: return None
    l = ((3 * x1 * x1 + A) * pow(2 * y1, -1, p) if P == Q else (y2 - y1) * pow(x2 - x1, -1, p)) % p
    x3 = (l * l - x1 - x2) % p
    return (x3, (l * (x1 - x3) - y1) % p)

def sqrt_mod(n, p):
    n %= p
    if n == 0: return 0
    for r in range(p):  # p small; deterministic
        if r * r % p == n: return r

def logs_of_xbox(p, A, B, N, Bbox):
    # first point with smallest x is generator (N prime => any non-O point generates)
    x0 = next(x for x in range(p) if pow((x ** 3 + A * x + B) % p, (p - 1) // 2, p) in (0, 1) and (x**3+A*x+B) % p != 0 or (x**3+A*x+B) % p == 0)
    G = (x0, sqrt_mod(x0 ** 3 + A * x0 + B, p))
    xlog = {}
    P = None
    xs_by_log = np.empty(N, dtype=np.int64); xs_by_log[0] = -1
    for k in range(1, N):
        P = add(P, G, p, A); xs_by_log[k] = P[0]
    return xs_by_log

def conv(u, v):
    n = len(u); L = 1 << (2 * n - 1).bit_length()
    r = np.fft.irfft(np.fft.rfft(u, L) * np.fft.rfft(v, L), L)[:2 * n - 1]
    r = np.rint(r).astype(np.int64); out = r[:n].copy(); out[:n - 1] += r[n:]
    return out

def run(p, exps, ms):
    reps, chi = classes(p)
    rows = []
    L = 1 + math.log(p); bound2 = 6 * math.sqrt(p) * (L * L + 2 * L)
    for A, B in reps:
        N = order(p, A, B, chi)
        if not is_prime(N) or N == p: continue  # skip anomalous too (N=p)
        xs = logs_of_xbox(p, A, B, N, None)
        for e in exps:
            Bb = max(2, int(round(p ** e)))
            ind = ((xs >= 0) & (xs < Bb)).astype(np.float64)
            F = int(ind.sum())
            for m in ms:
                D = ind.copy()
                for _ in range(m - 1): D = conv(D, ind)
                Dn = D[1:]  # R != O
                row = dict(p=p, A=A, B=B, N=N, exp=e, Bbox=Bb, F=F, m=m,
                           minD=int(Dn.min()), maxD=int(Dn.max()),
                           uncovered=float((Dn == 0).mean()),
                           poisson_uncovered=math.exp(-F ** m / N / (2 if m == 2 else 6) ) )
                if m == 2:
                    dev = float(np.abs(Dn - (Bb / p) ** 2 * (N - 2)).max())
                    row.update(maxdev=dev, lemma1_bound=bound2, lemma1_ok=dev <= bound2)
                rows.append(row)
    return rows

if __name__ == '__main__':
    primes = [int(t) for t in sys.argv[1].split(',')]
    allrows = []
    for p in primes:
        ms = [2, 3] if p <= 2100 else [2]
        allrows += run(p, [0.5, 0.6, 0.75, 0.9], ms)
        print(p, len(allrows), file=sys.stderr)
    json.dump(allrows, open('census.json', 'w'))
