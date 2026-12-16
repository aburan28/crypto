"""Held-out acquisition trial and independent checks of the constants."""
from fractions import Fraction as F
from math import comb
from itertools import product
from panel import panel


def occupancy():
    # Count words with no singleton by a distinguished first block of a
    # partition of labelled positions. Compare to direct words and the bound.
    from functools import lru_cache
    @lru_cache(None)
    def good(n,q):
        if q == 0:
            return 1
        if n == 0:
            return 0
        return n*sum(comb(q-1,k-1)*good(n-1,q-k) for k in range(2,q+1))
    for n in range(1,6):
        for q in range(1,7):
            direct = sum(all(row.count(j)!=1 for j in set(row))
                         for row in product(range(n),repeat=q))
            assert direct == good(n,q)
    for n in (64,256,1024):
        for q in range(2,n//16+1):
            assert good(n,q)**2 <= (4*q*n)**q
    print('occupancy counts via partitions and direct words passed')


def constants():
    # Small-circuit geometric ratio. Use e < 3 throughout.
    for m in range(2,2049):
        assert m*4 <= 2*(1 << m)
    # large circuit tail. At alpha=2^-12, e^2/alpha < 2^16.
    # (3/4)^(d/32) < exp(-d/128) and 16*ln2/4096 < 1/256.
    assert 9*4096 < 2**16 and F(16,4096) == F(1,256)
    assert F(3,4)**4 < F(1,3)
    for n in range(16,2049):
        L = (n+15)//16
        assert n-n//4-1-2*(L-1) >= F(n,2)
    alpha = F(1,4096)
    for m,n in [(3,65536),(32,65536),(512,65536),(1024,65536)]:
        d = m*n
        tau = alpha*d/2
        ratio = 24*tau/d
        small = ratio**2/(1-ratio)
        # d exp(-d/256) < d 2^(-d/256), using e > 2.
        large = F(d,2**(d//256)) if n//16 <= alpha*d else 0
        long = tau/(alpha*d-tau)**2
        assert small+large+long < F(1,20)
        print('m n',m,n,'max tD',tau,'large range',bool(large),
              'total upper at budget',f'{float(small+large+long):.8f}')
    # A concrete interior value of q for the rank-exposure argument.
    m,n = 512,65536
    d = m*n
    q = 6144
    tau = d//8192
    assert n//16 < q < d//4096
    z = (m//2)*(n//16)
    # q! >= (q/e)^q, e < 3. Exact comparison without logs.
    left = comb(d,q-1)*(3*tau)**q * 3**z
    right = q**q * 4**z
    assert left << (d//256) < right
    print('q=6144 pivot term below 2^(-131072), checked by integers')


if __name__ == '__main__':
    occupancy()
    constants()
    panel((3329,3,17,3407),1503329,15)
