"""Exact size envelopes and a growing family of residual equations."""
from fractions import Fraction as F
from math import comb, factorial, isqrt, perm
from pathlib import Path
from random import Random
import sys
from verify import incidence, differences
from fibers import rank, netrank
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'g16'))
from audit import ceil_log2, S


def upper_root(x):
    # Round up to a power of two.
    return F(2)**((ceil_log2(x)+1)//2)


def budget(b, c):
    lo = 2**(b-1)
    up = 2**((b+2)//3)
    n, t = (4*(up+1)+2)//3, 3*c*up
    rho = F(up+1, lo)
    cap = F(27, 2**((b-1)//3))
    C = isqrt(12**2*3**11)
    few = F(t*2*C+comb(t, 2)*(2*C)**2, lo)
    ordinary = q12 = F(0)
    mixed = F(n, lo)+F(1, n)
    for q in range(3, 13):
        K = sum(S(q, k, 2)*n**k for k in range(1, q//2+1))
        h = q//2
        P = S(q, h, 2)*n**h
        for l in range(3, q+1):
            coeff = F(perm(t, l)*S(q, l, 1), factorial(q)*lo**l*n**(q-l))
            if l < q:
                coeff *= rho
            if q == 10 and l == 3:
                ordinary += coeff*(K**3-P**3+P**3*mixed)
            elif q == 12 and l == 3:
                one = 3*P**2*S(q, h-1, 2)*n**(h-1)
                q12 += coeff*(K**3-P**3-one + one*mixed + P**3*rho)
            elif q == 12 and l == 4:
                q12 += coeff*(K**3-P**3+P**3*(mixed+rho))
            else:
                ordinary += coeff*K**3
    contrast = F(3*6*13**2*perm(t, 3)*n**2, lo**2)
    double = 36*6*upper_root(F(perm(t, 3)*n**11, lo**3)*rho*(F(1, lo)+F(1, n*n))**2)
    parts = cap, few, ordinary, q12, contrast, double
    print(b, c, *map(ceil_log2, parts+(sum(parts),)))


def family(v):
    r = 1009
    h = 2*v
    ps = tuple(tuple((i+s) % h for i in range(h)) for s in (0, 1, -1))
    w = (0,)*h+tuple(1+i % v for i in range(h))
    A = incidence(ps)
    B = differences(A, w)
    assert rank(A, r) == 2*h-1 and netrank(A, w, v+1, r) == 1
    assert rank(B, r) == 3*v-1 and rank([b[:h] for b in B], r) == h-1
    D = []
    for i in range(v):
        row = [0]*(3*h)
        for j, a in ((i, 1), (i+v, -1)):
            row[h+(j-1) % h] = a
            row[2*h+j] = -a
        D.append(tuple(row))
    assert all(sum(x != 0 for x in col) == 1 for col in list(zip(*D))[h:])
    assert rank(D, r) == v and rank(B+D, r) == rank(B, r)
    # Genuine distinct columns are possible. Pick y, then z from chosen
    # half-periodic differences, and x from the first target.
    rng = Random(180000+v)
    for c in range(2, 100):
        y = rng.sample(range(r), h)
        z = [(y[(i-1) % h]-c*(i % v)) % r for i in range(h)]
        x = [(-a-b) % r for a, b in zip(y, z)]
        if len(set(z)) == len(set(x)) == h:
            assert all(sum(a*t for a, t in zip(row, x+y+z)) % r == 0 for row in B)
            break
    else:
        raise AssertionError('no distinct assignments')
    # Bare G16 exponent and the two gains before fractional powers.
    old = v-3
    print('v rows tags old two-bases disjoint', v, 4*v, v+1, old, old-v, old-2*v)


if __name__ == '__main__':
    print('b c ceil-log2 cap few ordinary q12 contrast double total')
    for b in (256, 512, 1024):
        for c in (1, 256):
            budget(b, c)
    for v in range(2, 21):
        family(v)
