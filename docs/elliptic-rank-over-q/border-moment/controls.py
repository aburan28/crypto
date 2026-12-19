"""Compare the border recurrence with an orbit count, using exact integers."""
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

def row(v, wrong=False):
    w = [Q(0)]*(len(v)+1)
    for j, p in enumerate(v):
        up = p / 2**(j + int(wrong and j>0))
        w[j+1] += up
        if j:
            w[j-1] += p-up
    return w

N = 32
rows = [[Q(1)]]
bad = [Q(1)]
wrong = 0
for n in range(1, N+1):
    rows.append(row(rows[-1]))
    bad = row(bad, True)
    exact = [orbit(n, j) for j in range(n+1)]
    assert rows[-1] == exact and sum(exact) == 1
    wrong += bad != exact
assert wrong == N-1
print("orbit rows", N+1, "wrong border rows detected", wrong)

def poly(k, x):
    return prod(x-2**i for i in range(k))

mom = 0
for s, v in enumerate(rows):
    for k in range(N+2):
        got = sum(p*poly(k,2**j) for j,p in enumerate(v))
        assert got == Q(poly(k,2**s)*2**(k*(k+1)//2), 2**(s*k))
        mom += 1
print("raw moments including boundary", mom)

checks = 0
for r in range(2,N+1,2):
    q = Q(1,2**(r*(r-1)//2))
    tail = [Q(s>=r) for s in range(N+1)]
    for n in range(1,17):
        tail = [sum(p*tail[j] for j,p in enumerate(v)) for v in rows]
        assert all(a<=b for a,b in zip(tail,tail[2:]))
        assert tail[r] == q**n
        for s in range(r,N+1,2):
            assert q**n <= tail[s] <= 2*q**n
            checks += 1
print("two-sided finite tails", checks)
