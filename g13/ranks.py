"""Integer bounds for the column-rank process. Independent small-rank audit."""
from itertools import product
from math import comb
from collections import Counter


def counts(B, t):
    # Upper number of ordered B-tuples of even t-bit columns, by final rank,
    # compatible with some full-support normal over a prime field r>t.
    assert t >= 2 and t % 2 == 0 and B >= 0
    a = [1]+[0]*(t-1)
    for _ in range(B):
        a = [n*min(1 << k, comb(t, t//2)) + (a[k-1] << (t-1) if k else 0)
             for k, n in enumerate(a)]
    return a


def tail(B, H, t, gain):
    # Upper log2 rounded UP on Pr[max discrepancy > 2^-gain].
    c = counts(B, t)
    num = sum(x << (t-k) for k, x in enumerate(c))
    return (num-1).bit_length() + H + t*gain - B*(t-1)


def brute():
    # No rank recursion here. Exhaust all candidate normals and use the
    # number of left null vectors to obtain the rank of each column tuple.
    p, t, B = 5, 4, 4
    cols = [x for x in product(range(2), repeat=t) if sum(x)%2 == 0]
    normals = list(product(range(p), repeat=t))
    good = sum(1 << i for i,v in enumerate(normals) if all(v))
    perp = [sum(1 << i for i,v in enumerate(normals)
                if sum(a*b for a, b in zip(x, v)) % p == 0) for x in cols]
    by_nullity = {p**(t-k): k for k in range(t+1)}
    for n in range(B+1):
        prof = Counter()
        for choices in product(range(len(cols)), repeat=n):
            common = (1 << len(normals))-1
            for i in choices:
                common &= perp[i]
            if common & good:
                prof[by_nullity[common.bit_count()]] += 1
        limit = counts(n, t)
        assert all(prof[k] <= limit[k] for k in range(t))
        assert not prof[t]
    print('t=4 r=5 B=4 by rank', [prof[i] for i in range(t)], 'upper', limit)


if __name__ == '__main__':
    brute()
    for B in (64, 128, 192, 256, 512, 1024, 2048):
        values = [tail(B, B+1, t, 3) for t in range(12, 50, 2)]
        print('B', B, 'H=B+1 delta=1/8 best even t tested', 12+2*values.index(min(values)),
              'log2 tail upper', min(values), 'at t=32', tail(B, B+1, 32, 3))
    for B in (256, 512, 1024, 2048, 4096):
        gain = B//64
        print('B', B, 't=24 gain', gain, 'log2 tail upper', tail(B, B+1, 24, gain))
