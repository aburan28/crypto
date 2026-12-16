"""Exhaustive affine seed and target counts on a five-element public fixture."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, permutations, product
from math import factorial, perm, prod
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'g15'))
from fibers import Curve, netrank, rank
from hash_check import key

E = Curve(7, 1, 1, 5)
r, h = E.r, 17
N = h*(h-1)
enc = [key(E, p) for p in E.points]
assert len(set(enc)) == r and max(enc) < h
triples = list(permutations(range(r), 3))


def seeds(w):
    return Counter(tuple(i for i, x in enumerate(enc) if (a*x+b) % h < w)
                   for a in range(1, h) for b in range(h))


def partitions(k):
    if k == 0:
        yield ()
    else:
        for a in partitions(k-1):
            for j in range(max(a, default=-1)+2):
                yield a+(j,)


def canon(z):
    d = {}
    return tuple(d.setdefault(x, len(d)) for x in z)


def template(m):
    # Alternating two matchings. Adding the third slot gives K_3,3.
    return [tuple((i+delta*j) % 3 for delta in (1, 0, 2)[:m])
            for i in range(3) for j in range(2)]


def fields(m):
    A = [tuple(int(c == j) for c in x for j in range(3)) for x in template(m)]
    assert rank(A, r) == 5 and all(rank(A[:i]+A[i+1:], r) == 5 for i in range(6))
    result = {}
    for p in partitions(6):
        l = len(set(p))
        u = [sum((-1)**i for i, b in enumerate(p) if b == j) for j in range(l)]
        B = [tuple(x-y for x, y in zip(A[i], A[p.index(j)]))
             for i, j in enumerate(p) if i != p.index(j)]
        for field in (3, 5, 7):
            g = netrank(A, p, l, field)
            assert g == int(any(x % field for x in u))
            assert rank(B, field) == 6-l-(1-g)
        result[p] = (l, sum(x % r != 0 for x in u))
    assert len(result) == 203
    assert netrank(A, (0, 1)*3, 2, 3) == 0
    assert netrank(A, (0, 1)*3, 2, 5) == 1
    return result


def sum_oracle(m):
    # Repeated equalities are kept. Every distinct slot tuple is checked by points.
    sums = {}
    for v in product(range(r), repeat=m):
        p = None
        for i in v:
            p = E.plus(p, E.points[i])
        sums[v] = E.points.index(p)
        assert sums[v] == sum(v) % r
    slots = template(m)
    def values(xs):
        return tuple(sums[tuple(x[i] for i, x in zip(row, xs))] for row in slots)
    return values


def stream_count(bases, t):
    # Independent direct enumeration: choose the actual sets and an unordered
    # cycle once (sorted X, all permutations of three Y). Enumerate tagged edges.
    streams = []
    for z in combinations_with_replacement(range(r), t):
        ways = factorial(t)//prod(factorial(k) for k in Counter(z).values())
        options = [[i for i, y in enumerate(z) if y == j] for j in range(r)]
        streams.append((ways, options))
    assert sum(k for k, _ in streams) == r**t
    counts = Counter()
    hit = neutral = 0
    for (xs, a), (ys, b) in product(bases.items(), repeat=2):
        cycles = [tuple(((x[0]+y[0]) % r, (x[1]+y[0]) % r,
                         (x[1]+y[1]) % r, (x[2]+y[1]) % r,
                         (x[2]+y[2]) % r, (x[0]+y[2]) % r))
                  for x in combinations(xs, 3) for y in permutations(ys, 3)]
        if not cycles:
            continue
        for ways, options in streams:
            yes = no = False
            weight = ways*a*b
            for cycle in cycles:
                for labels in product(*(options[k] for k in cycle)):
                    u = [0]*t
                    for plus, minus in zip(labels[::2], labels[1::2]):
                        u[plus] += 1
                        u[minus] -= 1
                    s = sum(x % r != 0 for x in u)
                    yes |= bool(s)
                    no |= not s
                    counts[len(set(labels)), s] += weight
            hit += weight*yes
            neutral += weight*no
    total = N*N*r**t
    print('seed/stream cases', total, 'Pr[net six]', F(hit, total),
          'Pr[neutral six]', F(neutral, total))
    return Counter({k: F(a, total) for k, a in counts.items()})


def audit(m, w):
    t = 5 if m == 2 else 6
    tags = fields(m)
    bases = seeds(w)
    assert sum(bases.values()) == N
    n = max(map(len, bases))
    mass = {x: sum(k for s, k in bases.items() if set(x) <= set(s)) for x in triples}
    rho = F(w, h)
    assert (F(max(mass.values()), N) > rho**3) == (w == 3)
    print('slots', m, 'w', w, 'cap', n, 'rho^3', rho**3,
          'max triple', F(max(mass.values()), N), 'streams length', t)
    hist = Counter()
    unweighted = Counter()
    sums = sum_oracle(m)
    for xs in product(triples, repeat=m):
        z = canon(sums(xs))
        hist[z] += prod(mass[x] for x in xs)
        unweighted[z] += 1
    assert sum(hist.values()) == sum(mass.values())**m
    assert sum(unweighted.values()) == 60**m
    moments, active = Counter(), Counter()
    tested = 0
    ratio = F(0)
    excess = 0
    for p, (l, s) in tags.items():
        if l > t:
            continue
        compatible = [z for z in unweighted if all(z[i] == z[p.index(j)]
                                                    for i, j in enumerate(p))]
        mass_p = F(sum(hist[z] for z in compatible), N**m)
        if s:
            bound = n**(3*m-6+l)*(rho if l < 6 else 1)
            assert mass_p <= bound
            ratio = max(ratio, mass_p/bound)
            tested += 1
            excess += mass_p > sum(unweighted[z] for z in compatible)*rho**(3*m)
        weight = mass_p*F(perm(t, l), r**l)
        moments[l, s] += weight
        if weight:
            active[l, s] += 1
    print('net tag patterns checked', tested, 'peak ratio to slot bound', ratio,
          'patterns above independent membership estimate', excess)
    if m == 2:
        moments = Counter({k: v/6 for k, v in moments.items()})
        assert moments == stream_count(bases, t)
        print('both counts agree, unordered cycles')
    else:
        print('ordered assignments, seed triples', N**m, 'true equality types', len(hist))
    print('tag count, active count | patterns with mass | expectation')
    for k in sorted(active):
        print(k, active[k], moments[k])
    assert any(s and l < 6 for l, s in active)
    assert any(s == 0 for l, s in active)


if __name__ == '__main__':
    for m, w in product((2, 3), (3, 7)):
        audit(m, w)
