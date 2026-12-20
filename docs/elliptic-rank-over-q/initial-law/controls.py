"""Check total variation by independent orbit counts, using exact integers."""
from fractions import Fraction as Q
from math import prod

def gl(n):
    return prod(2**n - 2**i for i in range(n))

def sp(m):
    return 2**(m*m) * prod(4**i - 1 for i in range(1, m+1))

def orbit(n, j):
    r = n-j
    if r % 2:
        return Q(0)
    count = Q(gl(n), gl(j)*sp(r//2)*2**(j*r))
    assert count.denominator == 1
    return count / 2**(n*(n-1)//2)


def tv(x, y):
    return sum(abs(a-b) for a, b in zip(x, y, strict=True))/2

def rate(i):
    return Q(2, 3*4**i)

N = 32
rows = []
for i in range(N+1):
    row = [orbit(2*i, 2*j) for j in range(i+1)] + [Q(0)]*(N-i)
    assert sum(row) == 1
    assert sum((4**j-1)*p for j, p in enumerate(row)) == 2-3*rate(i)
    for k, prev in enumerate(rows):
        assert tv(prev, row) <= rate(k)-rate(i)
    rows.append(row)
print("Orbit counts through size 64, 33 first moments and 528 total variation comparisons passed")

# Test the law after additional transitions at all available thresholds.
for m in range(1, N+1):
    test = [Q(j >= m) for j in range(N+1)]
    for n in range(6):
        test = [sum(p*t for p, t in zip(row, test, strict=True)) for row in rows]
        for i in range(N):
            assert 0 <= test[i+1]-test[i] <= rate(i)-rate(i+1)
print("32 thresholds and 6 depths passed all 6144 adjacent comparisons")

gap = tv(rows[0], rows[1])
assert gap == rate(0)-rate(1) == Q(1, 2)
assert gap > Q(1, 2)*(1-Q(1, 4))
assert sum(rows[1][:1]) == Q(1, 2)
print("Rejected reduced coefficient 1/2 and missing final atom at size 2")
