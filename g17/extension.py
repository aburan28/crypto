"""Growing arity and finite estimates. Integer or rational checks throughout."""
from fractions import Fraction as F
from math import comb, factorial, perm, isqrt
from pathlib import Path
from random import Random
import sys
from census import rank, delta
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'g16'))
from audit import S, ceil_log2


def envelope(b, c):
    lo, up = 2**(b-1), 2**((b+2)//3)
    n = (4*(up+1)+2)//3
    t = 3*c*up
    rho = F(up+1, lo)
    cap = F(27, 2**((b-1)//3))
    C = isqrt(121*3**10)
    few = F(t*2*C+comb(t, 2)*(2*C)**2, lo)
    rest = critical = old = F(0)
    for q in range(3, 12):
        K = sum(S(q, k, 2)*n**k for k in range(1, q//2+1))
        for l in range(3, q+1):
            coeff = F(perm(t, l)*S(q, l, 1), factorial(q)*lo**l*n**(q-l))
            if l < q:
                coeff *= rho
            if (q, l) == (10, 3):
                P = (S(10, 5, 2)*n**5)**3
                old = coeff*K**3
                critical = coeff*(K**3-P+P*n*(F(1, lo)+F(1, n*n)))
            else:
                rest += coeff*K**3
    print('b c', b, c, 'ceil log2 cap few old10 new10 others total',
          *map(ceil_log2, (cap, few, old, critical, rest, cap+few+critical+rest)))


def incidence(ps):
    h = len(ps[0])
    inv = [tuple(p.index(i) for i in range(h)) for p in ps]
    return [tuple(int(j == (i if i < h else v[i-h])) for v in inv for j in range(h))
            for i in range(2*h)]


def test_families(m):
    h = m+2
    field = 101
    I = tuple(range(h))
    shift = lambda k: tuple((i+k) % h for i in I)
    tag = tuple(range(m-1))+(0,)*3+(m-1,)*h
    u = [tag[:h].count(j)-tag[h:].count(j) for j in range(m)]
    assert all(x % field for x in u)
    duplicate = [I]*(m//2)+[shift(1)]*(m-m//2)
    A = incidence(duplicate)
    B = delta(A, tag)
    assert rank(A, field) == 2*h-1 and rank(B, field) == h+2
    if m >= 4:
        assert 2*m-3 > (m-2)*2
        assert all((m-1)+(k-1) <= (m-2)*2 for k in (m//2, m-m//2))
    D = [tuple(int(a == j)-int(b == j) for j in range(m))
         for a, b in zip(tag[:h], tag[h:])]
    assert rank([u]+D, field) == m-1
    if m >= 4:
        assert any(rank([u, D[j], D[(j+1) % h]], field) == 3 for j in range(h))
    if all(h % k for k in range(2, isqrt(h)+1)):
        A = incidence([shift(i) for i in range(m)])
        B = delta(A, tag)
        for j in range(1, m):
            assert rank([row[:h]+row[j*h:(j+1)*h] for row in B], field) == h+2
        print('cyclic family, m h rank', m, h, rank(B, field))


def failure(h, a, m):
    b = h-a
    return F(m-1, comb(h, a))+sum(
        comb(b, k)*F(comb(h-b+k, k), comb(h, k))**(m-1)
        for k in range(1, b//2+1))


def cuts():
    # Test a prescribed directed triangle with all tags active.
    rng = Random(170301)
    for m in (5, 8, 16, 32, 64):
        h = m+2
        I = tuple(range(h))
        # Fixed first-slot directed cycle 0->1->2->0 in tag space.
        # Every other tag is a sink. Split the remaining edges among
        # the three sources, preserving nonzero imbalances at every tag.
        plus = [0, 1, 2]+[i % 3 for i in range(h-3)]
        minus = [1, 2, 0]+[3+i % (m-3) for i in range(h-3)]
        tag = tuple(plus+minus)
        assert all(plus.count(i) != minus.count(i) for i in range(m))
        ok = verified = 0
        for _ in range(96):
            ps = [I]+[tuple(rng.sample(I, h)) for _ in range(m-1)]
            if any(set(p[:3]) == set(range(3)) for p in ps[1:]):
                continue
            outside = set(range(3, h))
            seen = {3}
            while True:
                old = len(seen)
                for p in ps:
                    for i in outside:
                        if p[i] in outside and (i in seen or p[i] in seen):
                            seen.update((i, p[i]))
                if len(seen) == old:
                    break
            if seen != outside:
                continue
            ok += 1
            if verified < 2 and m <= 16:
                A = incidence(ps)
                B = delta(A, tag)
                row = [sum(a[j] for a in A[:3])-sum(a[j] for a in A[h:h+3])
                       for j in range(h*m)]
                assert rank(A, 101) == 2*h-1
                assert [any(row[j*h:(j+1)*h]) for j in range(m)] == [False]+[True]*(m-1)
                assert rank([tuple(x for x, z in zip(b, row) if not z) for b in B], 101) == h+1
                verified += 1
        print('formal matching sample m', m, 'sufficient passes / 96', ok,
              'rank checks', verified, 'upper failure ppm',
              -(-failure(h, 3, m)*10**6//1))


if __name__ == '__main__':
    for b in (256, 512, 1024):
        for c in (1, 256):
            envelope(b, c)
    for m in range(3, 18):
        test_families(m)
    print('two-block rank tests through m=17 passed')
    cuts()
