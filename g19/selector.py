"""Check the local predicate wiring and hostile fixed-code controls."""
from collections import Counter
from itertools import product, combinations
from fractions import Fraction as F
from math import isqrt
from random import Random
from weighted import Curve, key, select, hashed


def shape(b, m):
    # r and p are distinct parameters. Here b is the bit width of p.
    width = b+2
    address = (16*m*m-1).bit_length()
    K = 1 << address
    chunk = isqrt(b)
    pieces = (2*width+chunk-1)//chunk
    # Count coefficient ports once and two wires per address copy for
    # trivalent equality trees. One additional copy reaches distinctness.
    ports = m*(2*width+2*address*(pieces+1))
    degree = max(3, chunk+address, m*address)
    return K, address, width, chunk, pieces, ports, degree


def lookup():
    E = Curve(11, 1, 6, 13)
    h = 37
    rng = Random(192901)
    checked = 0
    for K in (4, 8, 16):
        seeds = [(rng.randrange(1, h), rng.randrange(h)) for _ in range(K)]
        d = h.bit_length()
        for block in range(1, 2*d+2):
            # Count every accepted output chunk. A wrong candidate on any
            # one chunk must be rejected independently of the other chunks.
            for i, (a, b) in enumerate(seeds):
                z = a+(b << d)
                assert select(seeds, i, d, block) == (a, b)
                for start in range(0, 2*d, block):
                    size = min(block, 2*d-start)
                    true = (z >> start) % (1 << size)
                    ports = [candidate for candidate in range(1 << size)
                             if (z >> start ^ candidate) & ((1 << size)-1) == 0]
                    assert ports == [true]
                    checked += 1 << size
            P, C = hashed(E, seeds, h, 19, block)
            naive = []
            for j, x in enumerate(E.points):
                for c, (a, b) in enumerate(seeds):
                    if key(E, x) % K == c and (a*key(E, x)+b) % h < 19:
                        naive.append((j, c))
            assert list(zip(P, C)) == naive
    print('all chunk candidates', checked, 'direct membership agreed')
    print('b m K address width chunk pieces selector_wire_upper degree')
    for b, m in ((64, 3), (256, 4), (1024, 8), (4096, 16), (65536, 32)):
        print(b, m, *shape(b, m))
    for b in [2**j for j in range(5, 26)]:
        for m in (2, isqrt(b), b):
            *_, ports, degree = shape(b, m)
            assert ports < 16*m*b
            assert degree**10 <= (16*m*b)**9


def adversarial():
    # Identity code. A single affine interval is a progression on the
    # abstract group itself. All slopes give the same sumset size.
    r, w, m, K = 1009, 10, 3, 256
    for weights in ((1, 1, 1), (1, 2, 3), (1, 2, 4)):
        sums = {sum(a*x for a, x in zip(weights, t)) % r for t in product(range(w), repeat=m)}
        assert len(sums) == 1+sum(weights)*(w-1)
        assert all(len({a*x % r for x in sums}) == len(sums) for a in range(1, r))
        print('single progression', weights, 'covered', len(sums), 'of', r)
    rng = Random(199103)
    support = []
    sizes = []
    for _ in range(128):
        seed = [(rng.randrange(1, r), rng.randrange(r)) for _ in range(K)]
        P = [j for j in range(r) if (seed[j % K][0]*j+seed[j % K][1]) % r < w]
        sizes.append(len(P))
        support.append(len({(x+2*y+4*z) % r for x, y, z in product(P, repeat=3)
                            if len({x % K, y % K, z % K}) == 3}))
    print('bucketed identity, binary, draws', len(sizes), 'size range', min(sizes), max(sizes),
          'support range', min(support), max(support), 'mean support', F(sum(support), len(support)))
    # Low bits are deliberately identical. A separate affine permutation
    # before taking two low bits must restore the average pair bound.
    r, K, h = 7, 4, 29
    code = [K*i for i in range(r)]
    assert len(set(x % K for x in code)) == 1
    hist = Counter()
    mass = 0
    for a, b in product(range(1, h), range(h)):
        colors = [(a*x+b) % h % K for x in code]
        for i, j in combinations(range(r), 2):
            hist[i, j] += int(colors[i] == colors[j])
        mass += sum(len({colors[i], colors[j], colors[k]}) == 3
                    for i, j, k in product(range(r), repeat=3))
    p = F(max(hist.values()), h*(h-1))
    alpha = F(mass, h*(h-1)*r**3)
    assert len(set(hist.values())) == 1 and p <= F(1, K)
    assert alpha >= 1-3*(F(1, K)+F(1, r))
    print('bad low bits raw good fraction 0, after prehash', alpha, 'distinct-pair collision', p)


if __name__ == '__main__':
    lookup()
    adversarial()
