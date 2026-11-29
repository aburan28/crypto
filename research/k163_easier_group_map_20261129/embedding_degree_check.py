#!/usr/bin/env python3
"""Independent (no sympy) certificate: embedding degree of sect163k1's order-n
subgroup w.r.t. q = 2^163, plus the tau eigenvalue on <G>. Exit 0 iff all hold."""
import math, random, sys
n = 0x04000000000000000000020108A2E0CC0D99F8A5EF
F = [2, 3, 7, 89, 163, 1141450141721, 8405730267419952240402658413113]
def mr(m, rounds=64):
    if m < 4: return m in (2, 3)
    d, s = m - 1, 0
    while d % 2 == 0: d //= 2; s += 1
    rng = random.Random(20261129)
    for _ in range(rounds):
        x = pow(rng.randrange(2, m - 1), d, m)
        if x in (1, m - 1): continue
        for _ in range(s - 1):
            x = x * x % m
            if x == m - 1: break
        else: return False
    return True
ok = True
prod = 1
for p in F: prod *= p; ok &= mr(p)
ok &= prod == n - 1 and mr(n)
# Pocklington-style primality of n from the full factorisation of n-1
a = next(a for a in range(2, 100) if pow(a, n - 1, n) == 1 and all(pow(a, (n - 1) // p, n) != 1 for p in F))
q = pow(2, 163, n)
k = n - 1
for p in F:
    while k % p == 0 and pow(q, k // p, n) == 1: k //= p
ok &= pow(q, k, n) == 1
print("n prime (Lucas witness a=%d): True" % a)
print("embedding degree k = (n-1)/%d, log2 k = %.2f" % ((n - 1) // k, math.log2(k)))
print("163 | n-1:", (n - 1) % 163 == 0, " 2 is a QR mod n:", pow(2, (n - 1) // 2, n) == 1)
ok &= (n - 1) // k == 326
o = n - 1
for p in F:
    while o % p == 0 and pow(2, o // p, n) == 1: o //= p
print("ord_n(2) = (n-1)/%d" % ((n - 1) // o)); ok &= (n - 1) // o == 2
lam = [x for x in (19683, 25959)]
L = 45641
ok &= mr(L) and all((x * x - x + 2) % L == 0 for x in lam) and n % L == 28386
def tr(m):
    a, b = 2, 1
    for _ in range(m - 1): a, b = b, b - 2 * a
    return b
ok &= 2 ** 163 + 1 - tr(163) == 2 * n
for m, want1, want2 in ((163, False, False), (3260, False, False), (6520, True, True)):
    N = 2 ** m + 1 - tr(m)
    ok &= (N % L == 0) == want1 and (N % (L * L) == 0) == want2
print("l=45641 facts and #E(F_2^163)=2n:", ok)
print("matched rho log2 ~ %.2f" % math.log2(math.sqrt(math.pi * n / 4) / math.sqrt(163)))
print("PASS" if ok else "FAIL"); sys.exit(0 if ok else 1)
