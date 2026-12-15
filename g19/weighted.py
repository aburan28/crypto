"""Public toy list, deterministic selector and merged point incidence."""
from collections import Counter, defaultdict
from itertools import product
from math import factorial, prod
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'g15'))
from fibers import Curve, rank, netrank, run
from hash_check import key


def symmetry(weights, r):
    return prod(factorial(c) for c in Counter(a % r for a in weights).values())


def threshold(r, m, h, J=1):
    # Smallest w with (rw/h)^m >= rJ.
    target = -(-(h**m*J)//r**(m-1))
    a = 0
    b = min(h, 1 << ((target.bit_length()+m-1)//m))
    while b-a > 1:
        mid = (a+b)//2
        if mid**m >= target:
            b = mid
        else:
            a = mid
    assert a**m*r**(m-1) < h**m*J <= b**m*r**(m-1)
    return b


def select(seed, k, width, chunk):
    # A local predicate checks a candidate slice against the description
    # indexed by the color. No scan over the point space occurs.
    row = seed[k]
    bits = row[0] | (row[1] << width)
    answer = 0
    for j in range(0, 2*width, chunk):
        length = min(chunk, 2*width-j)
        answer |= ((bits >> j) & ((1 << length)-1)) << j
    return answer & ((1 << width)-1), answer >> width


def hashed(E, seed, h, w, chunk=5):
    assert len(seed) & (len(seed)-1) == 0
    codes = [key(E, p) for p in E.points]
    assert len(set(codes)) == E.r and max(codes) < h
    table = [select(seed, j, h.bit_length(), chunk) for j in range(len(seed))]
    assert table == list(seed)
    points, colors = [], []
    for i, x in enumerate(codes):
        k = x % len(seed)
        a, b = table[k]
        if (a*x+b) % h < w:
            points.append(i)
            colors.append(k)
    return points, colors


def merged(tup, weights, n, r):
    v = [0]*n
    for j, a in zip(tup, weights, strict=True):
        v[j] = (v[j]+a) % r
    return tuple(v)


def point_sum(E, P, weights):
    # Each returned count includes additions to the identity if performed.
    m = len(P)
    if tuple(weights) == tuple(1 << j for j in range(m)):
        acc = P[-1]
        for p in reversed(P[:-1]):
            acc = E.plus(E.plus(acc, acc), p)
        return acc, 2*(m-1)
    if tuple(weights) == tuple(range(1, m+1)):
        acc = suffix = P[-1]
        for p in reversed(P[:-1]):
            suffix = E.plus(suffix, p)
            acc = E.plus(acc, suffix)
        return acc, 2*(m-1)
    if len(set(weights)) == 1 and weights[0] == 1:
        acc = P[0]
        for p in P[1:]:
            acc = E.plus(acc, p)
        return acc, m-1
    if tuple(weights) == (1, 1, 2):
        return E.plus(E.plus(P[0], P[1]), E.plus(P[2], P[2])), 3
    acc = None
    calls = 0
    for p, a in zip(P, weights):
        a %= E.r
        acc = E.plus(acc, E.mult(p, a))
        calls += 1+a.bit_count()+a.bit_length()
    return acc, calls


class Table:
    def __init__(self, E, pts, colors, weights, restricted=True):
        self.E, self.d = E, len(pts)
        self.fibers = defaultdict(list)
        self.adds = self.rows = self.ordered = 0
        seen = set()
        m, r = len(weights), E.r
        J = symmetry(weights, r)
        for t in product(range(self.d), repeat=m):
            if restricted and len({colors[i] for i in t}) < m:
                continue
            self.ordered += 1
            v = merged(t, weights, self.d, r)
            if v in seen:
                continue
            seen.add(v)
            x, adds = point_sum(E, tuple(E.points[pts[j]] for j in t), weights)
            assert x == E.points[sum(a*j for a, j in zip(v, pts)) % r]
            self.fibers[x].append(v)
            self.adds += adds
            self.rows += 1
        if restricted and all(a % r for a in weights):
            assert self.rows*J == self.ordered
        self.rank = rank(seen, r)
        self.accidental = self.rows-len(self.fibers)
        assert self.rank <= self.d
