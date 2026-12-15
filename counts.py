"""Exact APS counting checks on tiny additive prime groups. No curve input."""
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, prod, log2


def rows(sizes, split):
    m, s = len(sizes), sum(sizes)
    start = 0
    blocks = []
    for n in sizes:
        blocks.append(range(start, start+n))
        start += n
    supports = product(*blocks) if split else combinations(range(s), m)
    for support in supports:
        for tail in product((-1, 1), repeat=m-1):
            row = [0]*s
            for i, sign in zip(support, (1,)+tail):
                row[i] = sign
            yield row


def exact(r, sizes, split):
    m, s = len(sizes), sum(sizes)
    N = (prod(sizes) if split else comb(s,m))*2**(m-1)
    W = list(rows(sizes, split))
    assert len(W) == N
    # Independent point scalars and labels use identical tables, since
    # (a,b) -> (a+kb,b) is a bijection. Use a histogram for label zeros.
    hist = {}
    for v in product(range(r), repeat=s):
        mask = sum(1 << j for j, w in enumerate(W)
                   if sum(a*b for a,b in zip(w,v)) % r == 0)
        hist[mask] = hist.get(mask,0)+1
    total = r**(2*s)
    hits = mean = factorial2 = 0
    for x, nx in hist.items():
        for y, ny in hist.items():
            count = (x & ~y).bit_count()
            hits += nx*ny*(count>0)
            mean += nx*ny*count
            factorial2 += nx*ny*count*(count-1)
    q = F(r-1,r*r)
    mu, prob = N*q, F(hits,total)
    assert F(mean,total) == mu
    assert F(factorial2,total) == N*(N-1)*q*q
    assert mu/(1+mu-q) <= prob <= min(1,mu)
    print(r, sizes, 'blocks' if split else 'all', 'N', N, 'mean', mu,
          'Pr(hit)', prob, 'trials', round(float(1/prob),5))


def threshold(m, split):
    # r=2^256 is a scale only. Find the first total size with N >= 2^256.
    def enough(n):
        return (n**m if split else comb(n,m))*2**(m-1) >= 2**256
    lo, hi = 0, 1
    while not enough(hi):
        hi *= 2
    while hi-lo>1:
        mid = (hi+lo)//2
        if enough(mid):
            hi = mid
        else:
            lo = mid
    return hi*m if split else hi


if __name__ == '__main__':
    for case in [(5,(1,1,2)),(7,(1,1,1,1)),(3,(2,2,2)),(5,(1,1,1,2))]:
        for partition in (True,False):
            exact(*case, partition)
    print('m | log2 s all | log2 s blocks | log2 inverse mean at s=r^(1/m), blocks (continuous)')
    for m in (4,6,8,16,32,64):
        print(m, round(log2(threshold(m,False)),5), round(log2(threshold(m,True)),5),
              round(m*log2(m)-m+1,5))
