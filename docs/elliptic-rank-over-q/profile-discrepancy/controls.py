"""Check profile probabilities by independent orbit counts, using exact integers."""
from fractions import Fraction as Q
from math import prod, comb
from itertools import product
from functools import cache

def gl(n):
    return prod(2**n - 2**i for i in range(n))

def sp(m):
    return 2**(m*m) * prod(4**i - 1 for i in range(1, m+1))

@cache
def orbit(n, j):
    r = n-j
    if r % 2:
        return Q(0)
    count = Q(gl(n), gl(j)*sp(r//2)*2**(j*r))
    assert count.denominator == 1
    return count / 2**(n*(n-1)//2)



def mass(seq):
    return prod(orbit(a, b) for a, b in zip(seq, seq[1:]))

tested = 0
for d in range(1, 5):
    m = d+1
    start = list(range(2*m, -1, -2))
    # Fix the initial state. The Lean proof uses only 0 < initial mass <= 1.
    base = mass(start)
    assert 0 < base <= 1
    L = 2
    n = L*sum(comb(r, 2) for r in start[:-2])
    profiles = set()
    p = base/2**(n+1)
    for x in product(range(L+1), repeat=d):
        extra = n+1-sum(a*comb(r, 2) for a, r in zip(x, start))
        seq = tuple(r for r, a in zip(start, (*x, extra, 0), strict=True)
                    for _ in range(a+1))
        assert mass(seq) == p
        assert mass(seq[:-2]+(0,)) == 2*p  # drop one repeat at rank 2
        profiles.add(seq)
    assert len(profiles) == (L+1)**d
    for N in [2**(n-1), 2**(n-1)+1, 2**n]:
        expected = N*p
        for count in [0, 1, N]:
            assert abs(count-expected) >= base/4
        fractional = Q(round(expected*2**(n+1)), 2**(n+1))
        assert abs(fractional-expected) < base/4
        tested += len(profiles)
print(f"{tested} profile and sample-size pairs passed with exact orbit counts")
print("Detected shortened rank-two plateau and failure for fractional counts")

# Independent nearest-integer check over all dyadic sample brackets through 1024.
for N in range(1, 1025):
    n = (N-1).bit_length()
    for a in range(1, 65):
        b = Q(a, 64)
        y = N*b/2**(n+1)
        assert abs(round(y)-y) >= b/4
print("65536 nearest-integer checks passed")
