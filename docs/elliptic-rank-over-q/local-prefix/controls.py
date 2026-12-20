"""Exact nullity transitions from binary alternating matrices."""
from fractions import Fraction as F
from itertools import combinations


def row(n):
    pairs = list(combinations(range(n), 2))
    counts = [0]*(n+1)
    for bits in range(1 << len(pairs)):
        rows = [0]*n
        for index, (i, j) in enumerate(pairs):
            if bits >> index & 1:
                rows[i] |= 1 << j
                rows[j] |= 1 << i
        pivots = {}
        for v in rows:
            while v:
                p = v.bit_length()
                if p not in pivots:
                    pivots[p] = v
                    break
                v ^= pivots[p]
        counts[n-len(pivots)] += 1
    return [F(x, sum(counts)) for x in counts]


P = [row(n) for n in range(7)]
prob = [F(n > 1) for n in range(7)]
for n, p in enumerate(P):
    if sum(x*2**j for j, x in enumerate(p)) != 3-F(2, 2**n):
        raise ValueError("moment", n)
    if any(x and (j-n) % 2 for j, x in enumerate(p)):
        raise ValueError("parity", n)
for t in range(1, 17):
    prob = [sum(x*y for x, y in zip(p, prob)) for p in P]
    for n, value in enumerate(prob):
        rate = F(1, 8 if n%2 else 2)
        if value > F(4, 3)*rate**t or n in [2, 3] and value != rate**t:
            raise ValueError((n, t, value))
    if prob[2] <= F(4, 3)*F(1, 8)**t:
        raise ValueError("wrong parity went undetected")
print("Alternating matrices through size 6, 16 transitions, both sharp rates and wrong parity checked")
