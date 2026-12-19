"""Independent binary elimination and exact bordering probabilities."""
from fractions import Fraction as Q
from itertools import combinations
from math import prod


def brute(n):
    counts = [0] * (n+1)
    edges = list(combinations(range(n), 2))
    for mask in range(1 << len(edges)):
        rows = [0] * n
        for i, (a, b) in enumerate(edges):
            if mask & (1 << i):
                rows[a] ^= 1 << b
                rows[b] ^= 1 << a
        pivots = {}
        for x in rows:
            while x:
                lead = x.bit_length()
                if lead not in pivots:
                    pivots[lead] = x
                    break
                x ^= pivots[lead]
        counts[n-len(pivots)] += 1
    return [Q(v, sum(counts)) for v in counts]


def border(row):
    out = [Q(0)] * (len(row)+1)
    for j, p in enumerate(row):
        up = p / (1 << j)
        out[j+1] += up
        if j:
            out[j-1] += p-up
    return out


def tuples(s, k):
    return prod((1 << s)-(1 << i) for i in range(k))


rows = [[Q(1)]]
for _ in range(32):
    rows.append(border(rows[-1]))
for s in range(7):
    assert brute(s) == rows[s]
print("binary elimination agrees with bordering at sizes 0 through 6")
moments = leaks = 0
for r in range(2, 33, 2):
    k = r-1
    q = Q(1, 1 << (r*k//2))
    for s, row in enumerate(rows):
        expected = sum(p*tuples(j,k) for j,p in enumerate(row))
        if s >= k:
            assert expected == Q(tuples(s,k), 1 << (k*s-k*(k+1)//2))
        else:
            assert not expected
        moments += 1
    # In odd dimension r-1 the empty matrix keeps every tuple alive.
    assert rows[k][k] > q and tuples(k,k) > 0
    leaks += 1
    tail = [Q(i >= r) for i in range(33)]
    for depth in range(1, 13):
        tail = [sum(p*tail[j] for j,p in enumerate(row)) for row in rows]
        assert tail[r] == q**depth
        for s in range(r,33,2):
            assert q**depth / 9 <= tail[s] <= 2*q**depth
print("tuple moments", moments, "odd states violating contraction", leaks)
print("even tail checks", sum(range(1,17))*12)
# Equal, opposing endpoint errors attain the amplification factor five.
a,b,err,p = 2,3,Q(1,100),Q(1,2)
lo,hi = a*(p+err),b*(p-err)
assert abs((hi-lo)/(b-a)-p) == 5*err
print("endpoint error amplification 5 attained")
for r in range(2, 18, 2):
    q = Q(1, 1 << (r*(r-1)//2))
    for t in range(17):
        for n in range(13):
            cap = 1 + sum((1-q)/q**(i+1) for i in range(n) if i < t)
            assert cap == 1/q**min(n,t)
print("capped moment identities", 8*17*13)
