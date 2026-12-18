#!/usr/bin/env python3
"""D* ledger: the explicit exponent of the hidden factor D* = 2^{O(sqrt n)} in Zhang's bound
T <= D* (Y^10 + Y^6 n^{d/2}), read off the preprint's own counts (sources in brackets).
Every entry is a reading of the preprint's stated bounds, not a measurement; the Appendix-A
counts are its *stated* worst-case counts, not what an optimised implementation would do.

Lattice dimension s of one unrestricted Gaussian call (Lemma 10.3 / Prop. 8.1 / Lemma 9.1):
  a            sphere digits x_j                                   [(4.2): k0 <= a, kept as variables with the point-mass table]
  (4d-1)(2g+1) theta indices l_mu of the ordinary nets             [(4.4): h0 <= 4d-1 nets; table after (6.6): g levels; (6.5): 2 redundant digits per level + 1 top variable]
  d(6g+3)      per quotient (l, nu, k): g, j, 2g-j levels          [table after (6.6), middle difference; 2 digits per level + top variable each]
  2d           half-integer frequencies j_i and reciprocal indices k_i   [(9.5),(9.7): one pair per interval, d intervals]
  4d*ell       Lemma 9.1 short-box variables, 2m per step, m = 2d, ell steps   [Lemma 9.1: rank s + m + 2m ell, ell = O(log log n)]
Appendix A, one quadratic Gaussian call of rank s (Theorem A.1 proof):
  per level: 2 J0 Gram entries, J0 = 2^s, each averaging J0 linear-phase calls of rank r = 2s
  per linear-phase call of rank r: 2^{2r+1} parity queries, each <= 3^r descents x 2^{r+1} list entries
  depth: polynomial (k <= 4 H0)                                        -> 2^{(2s+1) + (2r+1) + r log2 3 + (r+1)} per level
Other D* factors (Lemma 10.1 proof): branches 2^{s_cols}, slope partitions (2g+4)^d, signs 2^d,
chain terms 2d, scale groups are inside n^{d/2}, queries (order search) a (8aB+1) J*.
"""
import math, sys

def params(n):
    a = math.ceil(math.sqrt(n))
    d = math.ceil(math.sqrt(12 * n / math.ceil(math.log2(n))))
    g = math.ceil(a / d)
    e = math.ceil(n / (2 * a)); A_rad = 2 ** e; B = A_rad ** 2 + 1; Y = B ** g
    return a, d, g, B, Y

def ledger(n, ell=None):
    a, d, g, B, Y = params(n)
    if ell is None: ell = max(1, math.ceil(math.log2(math.log2(n))))  # Lemma 9.1: first ell with (3/5)^ell ceil(log2(2 B0)) <= 1, B0 = n^{O(1)}
    s_sphere = a
    s_nets = (4 * d - 1) * (2 * g + 1)
    s_quot = d * (6 * g + 3)
    s_int = 2 * d
    s_short = 4 * d * ell
    s = s_sphere + s_nets + s_quot + s_int + s_short
    r = 2 * s
    gauss_level = (2 * s + 1) + (2 * r + 1) + r * math.log2(3) + (r + 1)
    s_cols = a + g * d
    comb = s_cols + d * math.log2(2 * g + 4) + d + math.log2(2 * d)
    Jstar = a * (B - 1) ** 2 / 4
    queries = math.log2(a * (8 * a * B + 1) * Jstar)
    logY = math.log2(Y)
    local = 6 * logY + (d / 2) * math.log2(n)      # the Y^6 n^{d/2} row with D* = 1
    outer = 10 * logY
    rho = n / 2 - 3 - 0.17                        # matched Pollard rho, field bits ~ n - 3
    return dict(n=n, a=a, d=d, g=g, log2B=math.log2(B), logY=logY, ell=ell,
                s=s, parts=(s_sphere, s_nets, s_quot, s_int, s_short), r=r,
                gauss_level=gauss_level, comb=comb, queries=queries,
                local=local, outer=outer, rho=rho)

if __name__ == "__main__":
    print("n = 3 + ceil(log2 q); all logs base 2; Gaussian exponent is per recursion level (depth polynomial, not counted)")
    print(f"{'bits':>5} {'a':>3} {'d':>3} {'g':>2} {'log2Y':>6} | {'s':>5} = sph+nets+quot+int+short | {'gauss/level':>11} {'comb':>6} {'queries':>7} | {'Y^6 n^(d/2)':>11} {'rho':>6} | {'kappa=gauss/sqrt(n)':>19}")
    for bits in (16, 32, 64, 128, 256, 512, 1024):
        L = ledger(bits + 3)
        p = L['parts']
        print(f"{bits:>5} {L['a']:>3} {L['d']:>3} {L['g']:>2} {L['logY']:>6.1f} | {L['s']:>5} = {p[0]}+{p[1]}+{p[2]}+{p[3]}+{p[4]} | {L['gauss_level']:>11.0f} {L['comb']:>6.1f} {L['queries']:>7.1f} | {L['local']:>11.1f} {L['rho']:>6.1f} | {L['gauss_level']/math.sqrt(L['n']):>19.1f}")
    print()
    print("Reading: the Appendix-A operation count alone, per tuple, is 2^(gauss/level) with the lattice dimension s counted")
    print("from the preprint's own variable list; it exceeds the Y^6 n^(d/2) row and matched rho by thousands of bits at every size.")
    print("Sensitivity: if only the sphere digits and one theta index per factor were lattice variables (s = a + 4d - 1 + 3d),")
    for bits in (128, 256):
        n = bits + 3; a, d, g, B, Y = params(n)
        s = a + 4 * d - 1 + 3 * d; r = 2 * s
        gl = (2 * s + 1) + (2 * r + 1) + r * math.log2(3) + (r + 1)
        print(f"  {bits} bits: s = {s}, gauss/level = {gl:.0f} bits, kappa = {gl/math.sqrt(n):.1f}")
