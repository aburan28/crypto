"""Exact discrepancy numerators and all adaptive rank-two parity constraints."""
from itertools import product
from math import comb
from windows import Curve, code


def sign(mask, x):
    return 1-2*((mask & x).bit_count() % 2)


def chars(B, ys, outputs, H):
    # Numerators with common denominator 2^B r.
    n, r = 1 << B, len(outputs)
    return [sum(sign(a, z)*sign(b, y) for z, y in enumerate(ys))*r
            - (0 if a else n*sum(sign(b, y) for y in outputs))
            for b in range(1 << H) for a in range(n)]


def spaces(N):
    # One ordered basis per binary plane. Include all lines separately.
    yield from ((0, a, a) for a in range(1, 1 << N))
    for a in range(1, 1 << N):
        for b in range(a+1, 1 << N):
            if b < (a ^ b):
                yield a, b, a ^ b


def bitset(rows):
    return sum(1 << x for x in set(rows))


def small():
    E = Curve(7, 1, 1, 5)
    B, H = 3, E.bits + 1
    N, r, n = B+H, E.r, 1 << B
    outputs = [code(E, p) for p in E.points]
    ambient = bitset(range(1 << N))
    legal = bitset(z+(y << B) for z in range(n) for y in outputs)
    plus = [bitset(x for x in range(1 << N) if sign(a, x) == 1) for a in range(1 << N)]
    planes = [(a, b, c, [x & y for x in (plus[a], ambient ^ plus[a])
                         for y in (plus[b], ambient ^ plus[b])]) for a,b,c in spaces(N)]
    assert len(planes) == 127+127*126//6
    count = equality = 0
    for w in product(range(r), repeat=B):
        ys = [outputs[sum(v for i,v in enumerate(w) if z >> i & 1) % r] for z in range(n)]
        rows = bitset(z + (y << B) for z, y in enumerate(ys))
        D = chars(B, ys, outputs, H)
        assert D[0] == 0
        delta = max(map(abs, D))
        assert delta > 0
        closure = ambient
        for a, b, c, cylinders in planes:
            missed = 0
            for j, cell in enumerate(cylinders):
                diff = (cell & rows).bit_count()*r - (cell & legal).bit_count()
                u, v = 1-2*(j//2), 1-2*(j%2)
                assert diff*4 == u*D[a] + v*D[b] + u*v*D[c]
                if not cell & rows:
                    missed += (cell & legal).bit_count()
                    closure &= ~cell
            assert missed <= 2*delta  # The L1 bound for the entire predicate.
            count += 1
        assert rows & closure == rows
        equality += closure == rows
    print('all rank 1/2 subspaces per instance', len(planes), 'projections', count,
          'cylinders (incl repeats/empty)', 4*count, 'exact ambient closures', equality, 'of 125')


def moment():
    # Test the 16th *centered* moment identity without rank assumptions.
    # Independent computation by convolution over the address XOR group.
    r, B, H = 5, 2, 4
    E = Curve(7, 1, 1, 5)
    outputs = [code(E, p) for p in E.points]
    n = 1 << B
    tests = 0
    for w in product(range(r), repeat=B):
        ys = [outputs[(w[0]*(z & 1)+w[1]*(z >> 1)) % r] for z in range(n)]
        D = chars(B, ys, outputs, H)
        for b in range(1 << H):
            v = [r*sign(b, y)-sum(sign(b,t) for t in outputs) for y in ys]
            for _ in range(4):
                v = [sum(v[i]*v[i ^ j] for i in range(n)) for j in range(n)]
            assert sum(x**16 for x in D[b*n:(b+1)*n]) == n*v[0]
            tests += 1
    print('centered Walsh 16th moment via independent XOR convolution', tests)


def concentration():
    r = 17
    # Enumerate all vectors of nonzero coefficients up to permutation and
    # independent sign by tracking arbitrary target atoms of subset sums.
    from itertools import combinations_with_replacement
    peak = cases = 0
    # Smaller arity control on ALL coefficients (including unbalanced signs).
    for v in product(range(1, 7), repeat=4):
        counts = [1]+[0]*6
        for a in v:
            counts = [c + counts[i-a] for i,c in enumerate(counts)]
        assert max(counts) <= comb(4, 2)
    for v in combinations_with_replacement(range(1, r//2+1), 16):
        counts = [1]+[0]*(r-1)
        for a in v:
            counts = [c + counts[i-a] for i,c in enumerate(counts)]
        peak = max(peak, max(counts))
        cases += 1
    assert peak == comb(16, 8) and cases == comb(23, 7)
    print('arity 16 mod 17, coefficient classes', cases, 'peak', peak, 'of 65536')
    # Tail with delta=2^(-B/80), H=B+1. Compare fifth powers, no floats.
    for B in (256, 1024, 2048, 4096, 16384):
        num = (1 << (5*(B+1+225+16)+B)) * peak**(5*B)
        den_exp = 15*5*B
        cap = ((num.bit_length()-den_exp)+4)//5
        assert num <= 1 << (den_exp+5*cap)
        print('B', B, 'upper tail < 2^', str(cap)+(' (vacuous)' if cap >= 0 else ''))
        if B == 2048:
            assert cap <= -50


if __name__ == '__main__':
    moment()
    concentration()
    small()
