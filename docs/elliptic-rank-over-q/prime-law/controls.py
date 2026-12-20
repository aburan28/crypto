"""Compute radical sizes from the torsion quotient and bilinear pairing."""
from itertools import product
from collections import Counter


def projection(x):
    # Modulo (0,1,1,1) and (1,1,1,0), retain the prime's two coordinates.
    r, i, s, j = x
    return i ^ s, j ^ r ^ s


def entry(t, mask, x, y):
    u, v = projection(x)
    w, z = projection(y)
    old = t * (u*z + v*w)
    return (old + sum(mask[2*i+j]*(x[i]*y[j+2] + y[i]*x[j+2])
                      for i in range(2) for j in range(2))) % 2


vectors = list(product(range(2), repeat=4))
assert {x for x in vectors if projection(x) == (0, 0)} == {
    (0, 0, 0, 0), (0, 1, 1, 1), (1, 1, 1, 0), (1, 0, 0, 1)}
for t in (0, 1):
    histogram = Counter()
    for mask in vectors:
        size = sum(all(entry(t, mask, x, y) == 0 for y in vectors) for x in vectors)
        histogram[size] += 1
        a, b, c, d = mask
        if a == 1-t and b == 0 and d == t:
            assert (size == 1) == bool(t)
    assert histogram == ({1: 10, 4: 6} if t else {1: 6, 4: 9, 16: 1})
    print("t", t, "radical sizes", sorted(histogram.items()))

# All squares of lifts, then their additive span.
squares = {(r*s, r*p, p*s, p*p) for r,s,p in product(range(2), repeat=3)}
span = {(0, 0, 0, 0)}
for m in squares:
    span |= {tuple(i ^ j for i, j in zip(v, m)) for v in span}
assert span == set(vectors)
assert squares != span
print("All 16 masks generated, single squares reach only", len(squares))
