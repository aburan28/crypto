"""Public point controls and exact two-equation character estimates."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import permutations, product
from math import ceil, prod
from types import SimpleNamespace
import pairs
from verify import incidence
from panel18 import triples, Curve, rank, netrank
from hash_check import key

ps = (pairs.I, (1,4,3,5,0,2), (4,2,5,0,3,1))
w = (0,)*6+(1,)*4+(2,)*2
small = Curve(5, 2, 1, 7)


def hashes(E, h, t):
    code = [key(E, P) for P in E.points]
    assert len(set(code)) == E.r and max(code) < h
    return Counter(tuple(i for i, x in enumerate(code) if (a*x+b) % h < t)
                   for a in range(1, h) for b in range(h))


def positive(E):
    r = E.r
    A = incidence(ps)
    # Translation gauge, and scale so the second target is 1.
    T = (0, 1, -2 % r)
    aug = [list(row)+[-T[tag]] for row, tag in zip(A, w)]
    aug += [[int(i == j) for i in range(19)] for j in (0, 6, 12)]
    M, p = pairs.reduce_rows(aug, r)
    assert 18 not in p
    free = [j for j in range(18) if j not in p]
    assert len(free) == 5
    count, first = 0, None
    for z in product(range(r), repeat=len(free)):
        X = [0]*18
        for j, x in zip(free, z):
            X[j] = x
        for j, row in zip(p, M):
            X[j] = -(row[18]+sum(row[k]*X[k] for k in free)) % r
        if all(len(set(X[i:i+6])) == 6 for i in (0, 6, 12)):
            count += 1
            if first is None:
                first = X
    print('positive gauge order', r, 'solutions', count)
    return first


def scan(E, ps, x, s):
    A = incidence(ps)
    # Pick a seed per slot supporting these selected points. The rest
    # of each actual fiber is intentionally dropped in this scanner test.
    h = 17 if E.r == 7 else 29
    D = hashes(E, h, h-2)
    accepted = [sum(c for a, c in D.items() if set(x[i:i+6]) <= set(a))
                for i in (0, 6, 12)]
    assert min(accepted) > 0
    pool = defaultdict(list)
    tags = []
    for row in A:
        P = None
        for j, a in enumerate(row):
            if a:
                P = E.plus(P, E.points[x[j]])
        assert P == E.points[sum(a*b for a, b in zip(row, x)) % E.r]
        pool[P].append(row)
        tags.append(list(pool).index(P))
    assert len(pool) == 3 and rank(A, E.r) == 11
    assert netrank(A, tags, 3, E.r) == int(s != 0)
    obs = triples(SimpleNamespace(E=E, fibers=pool), list(pool))
    assert obs['support_'+str(s)] == 1
    print('planted active', s, 'accepting seeds', accepted, 'tags', tuple(tags), dict(obs))
    if s == 0:
        # Give one row a fresh tag with the very same target value.
        assert tags.count(tags[0]) >= 2
        tags[0] = 3
        u = [tags[:6].count(j)-tags[6:].count(j) for j in range(4)]
        assert netrank(A, tags, 4, E.r) == 1
        good = sum(sum(b*c for b, c in zip(vec, u)) % E.r != 0
                   for vec in product(range(E.r), repeat=4))
        assert good == E.r**3*(E.r-1)
        print('same point, fresh tag', u, 'nonzero denominators', good, '/', E.r**4)


def plant():
    for E in (small, Curve(11, 1, 6, 13)):
        x = positive(E)
        if x:
            scan(E, ps, x, 3)
            break
    else:
        raise AssertionError('missing positive control')
    p, n = tuple((j+1) % 6 for j in pairs.I), tuple((j-1) % 6 for j in pairs.I)
    y = pairs.I
    z = p
    for x in permutations(range(small.r), 6):
        if len({(a+b+c) % small.r for a, b, c in zip(x, y, z)}) == 3:
            scan(small, (pairs.I, p, n), x+y+z, 0)
            return
    raise AssertionError('missing neutral control')


def energy(X, Y, a, b, r):
    count = Counter((a*x+b*y) % r for x, y in product(X, Y))
    return sum(v*v for v in count.values())


def both(t):
    E, h, r = small, 17, small.r
    D = hashes(E, h, t)
    n = ceil(F(r*t, h))
    base = {s: k for s, k in D.items() if len(s) <= n}
    cols = pairs.residual(w, ps, 0, r)
    cut = (0, 9)
    dual = tuple(pairs.nullspace([cols[j] for j in cut], r))
    units = pairs.bases(pairs.projection(cols, cut, r))
    assert len(dual) == 2 and units
    v = [tuple(sum(x*y for x, y in zip(row, col)) % r for row in dual) for col in cols]
    slopes = []
    for i, j in units:
        assert v[i] != (0, 0) and v[j] != (0, 0)
        k = int(v[i][0] == 0)
        slopes.append((v[i][k], v[j][k]))

    def table(s, start):
        hist = Counter({(0, 0): 1})
        for i in range(start, start+6):
            if i in cut:
                continue
            a, b = v[i]
            temp = Counter()
            for (u, z), ct in hist.items():
                for x in s:
                    temp[(u+a*x) % r, (z+b*x) % r] += ct
            hist = temp
        return hist
    left = {s: table(s, 0) for s in base}
    right = {s: table(s, 6) for s in base}
    totals = Counter()
    weight = sum(D.values())**2
    for X, Y in product(base, repeat=2):
        c = base[X]*base[Y]
        mass = sum(z*right[Y][-a % r, -b % r] for (a, b), z in left[X].items())
        moments = [energy(X, Y, a, b, r) for a, b in slopes]
        assert mass**2 <= n**4*prod(moments)
        totals['joint'] += c*mass
        for j, z in enumerate(moments):
            totals[j] += c*z
    mean = max(F(totals[j], weight*n**4) for j in range(4))
    assert mean <= F(1, r)+F(1, n**2)
    print('threshold', t, 'cap', n, 'seed pairs', weight,
          'mean capped joint count', F(totals['joint'], weight), 'max mean moment', mean)


def correlation():
    # Independent affine images of a fixed interval on the abstract group.
    # Translation drops out of energy. By scaling both lists only their
    # slope ratio matters, so this sums over every pair of affine seeds.
    for r, n in ((101, 5), (1009, 10)):
        m = [F(energy(range(n), range(n), 1, a, r), n**4) for a in range(1, r)]
        avg = sum(m)/len(m)
        assert avg <= F(1, r)+F(1, n*n)
        assert sum(v*v for v in m)/len(m) > avg**2
        ratio = sum(v**5 for v in m)/(len(m)*avg**5)
        print('order', r, 'n', n, 'mean', avg, 'aligned', max(m),
              'joint fifth / product', ratio)


if __name__ == '__main__':
    plant()
    for t in (5, 9, 13):
        both(t)
    correlation()
