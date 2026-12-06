#!/usr/bin/env python3
"""The counterexample row, checked with plain Python integers (no numpy).

p = 2^32 - 1441793, x_f = y_f = 4293394463, free bits [5, 18) of both operands,
l = 10, d = 26, pattern = low 10 bits of z = x*y mod p.

Budget: the lossless chain (Door4Chain.door1_closed, `4 * eps <= b`) at eps = b/4 needs
N(C, Z, c) <= 2^(b/2 + b/4) = 2^24 on every row it does not dispatch.  See fewwrap.out.
"""
from collections import Counter
from saddle import is_prime

p = (1 << 32) - 1441793
xf = yf = 4293394463
k, dx, l = 5, 13, 10

assert is_prime(p)
assert all((xf >> i) & 1 == 0 for i in range(k, k + dx)), "the free positions must be zero in x_f"
xs = [(xf + (1 << k) * u) % p for u in range(1 << dx)]
ys = [(yf + (1 << k) * v) % p for v in range(1 << dx)]
cnt = Counter()
for a in xs:
    for b in ys:
        cnt[(a * b) % p & ((1 << l) - 1)] += 1
tot = sum(cnt.values())
print(f"p = {p} (prime), x_f = y_f = {xf}, free bits [{k}, {k + dx}), l = {l}, d = {2 * dx}")
print(f"cube points: {tot} = 2^{tot.bit_length() - 1};  patterns that occur: {len(cnt)} of {1 << l}")
print(f"budget 2^(b/2 + b/4) = 2^24 = {2 ** 24};  uniform prediction 2^(b/2) = 2^16 = {2 ** 16}")
for c, n in cnt.most_common(6):
    print(f"pattern {c:5d}: {n:9d} points = {n / 2 ** 24:.4f} x budget "
          f"(e = {__import__('math').log2(n / 2 ** 16):+.3f} bits over 2^(b/2))")
a0 = p - xf
print(f"x mod p runs over 2^k u - a0 with a0 = {a0} = {a0 / (1 << (k + dx)):.4f} * 2^(k+dx), "
      f"a0 = {a0 % (1 << (l - k))} (mod 2^(l-k)): the integer products x'y' are 0 (mod 2^l) wherever q = 0, "
      f"and q = 0 on the first and third quadrants")
