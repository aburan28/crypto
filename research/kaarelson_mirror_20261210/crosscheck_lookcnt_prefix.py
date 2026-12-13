#!/usr/bin/env python3
"""Iteration 57 cross-check oracle: the brute-force PREFIX-CONSTRAINED count
Zc(m, R, tau) — the number of generic m-tuples of factor-base points whose
ENCODING STRING starts with tau, summing to R.

Encoding (L35_Challenge.lean `strings`): B = least B with B^m >= p; the factor
base = affine points with x < B; the string of a tuple = per point, the
Nat.size B bits of x (big-endian) then the sign bit [(p-1)/2 < y]. Genericity:
for each k >= 1 the partial sum before adding P_k is affine (not O) and has
x != x(P_k); the full sum = R != O.

Usage: crosscheck_lookcnt_prefix.py <p> <a> <b> <m> <Rx> <Ry> <tau-bitstring>
  (tau-bitstring: a sequence of '0'/'1', the encoding prefix; empty = no
  constraint). Prints the count.

This is the independent (non-circular) check for the lookCnt leaf's
prefix-constrained DP (engine_lexleast's zc, iteration 51).

Toy/development tier: [pcc:unverified][SCRATCH-UNCERTIFIED].
"""
import sys

def next_prime(n):
    while True:
        if all(n % d for d in range(2, int(n**0.5) + 1)):
            return n
        n += 1

def curve_points(p, a, b):
    sq = {}
    for y in range(p):
        sq.setdefault(y * y % p, []).append(y)
    pts = []
    for x in range(p):
        r = (x * x * x + a * x + b) % p
        for y in sq.get(r, []):
            pts.append((x, y))
    return pts

def add(P, Q, p, a):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        lam = (3 * x1 * x1 + a) * pow(2 * y1, -1, p) % p
    else:
        lam = (y2 - y1) * pow(x2 - x1, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    return (x3, (lam * (x1 - x3) - y1) % p)

def enc_point(P, p, sizeB):
    x, y = P
    bits = [(x >> j) & 1 for j in range(sizeB - 1, -1, -1)]  # big-endian
    bits.append(1 if (p - 1) // 2 < y else 0)                # sign bit
    return bits

def main():
    p = int(sys.argv[1]); a = int(sys.argv[2]); b = int(sys.argv[3])
    m = int(sys.argv[4]); rx = int(sys.argv[5]); ry = int(sys.argv[6])
    tau = [c == '1' for c in sys.argv[7]] if len(sys.argv) > 7 else []
    p = next_prime(p)
    B = 1
    while B ** m < p:
        B += 1
    sizeB = B.bit_length()
    fb = [P for P in curve_points(p, a, b) if P[0] < B]
    R = (rx, ry)
    count = 0
    def rec(k, S, chosen):
        nonlocal count
        if k == m:
            if S is not None and S == R:
                # encode the tuple, check the prefix
                bits = []
                for P in chosen:
                    bits.extend(enc_point(P, p, sizeB))
                if len(tau) <= len(bits) and all(bits[i] == tau[i] for i in range(len(tau))):
                    count += 1
            return
        for P in fb:
            if k > 0:
                if S is None or S[0] == P[0]:
                    continue
            S2 = add(S, P, p, a) if k > 0 else P
            if k + 1 == m and S2 is None:
                continue
            chosen.append(P)
            rec(k + 1, S2, chosen)
            chosen.pop()
    rec(0, None, [])
    print(count)

if __name__ == "__main__":
    main()
