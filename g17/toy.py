"""Independent normalized point counting and exact affine-seed weights."""
from collections import Counter
from itertools import product, permutations, combinations
from fractions import Fraction as F
from math import ceil, prod
from census import I, A_matrix, delta, rank, netrank, mixed
from fibers import Curve
from hash_check import key

ps = (I, (1, 2, 3, 4, 0), (2, 3, 4, 0, 1))
E = Curve(5, 2, 1, 7)
r, h = E.r, 17
codes = tuple(key(E, x) for x in E.points)
assert len(set(codes)) == r and max(codes) < h
N = h*(h-1)


def all_bases(w):
    return Counter(tuple(i for i, x in enumerate(codes) if (a*x+b) % h < w)
                   for a in range(1, h) for b in range(h))


def normalized(B):
    # Add the three translation gauges and solve by reducing columns.
    M = [list(row) for row in B]
    for j in (0, 5, 10):
        M.append([int(i == j) for i in range(15)])
    pivot = []
    for j in range(15):
        i = len(pivot)
        k = next((l for l in range(i, len(M)) if M[l][j] % r), None)
        if k is None:
            continue
        M[k], M[i] = M[i], M[k]
        M[i] = [a*pow(M[i][j], -1, r) % r for a in M[i]]
        for k in range(len(M)):
            if k != i and M[k][j] % r:
                M[k] = [(a-M[k][j]*b) % r for a, b in zip(M[k], M[i])]
        pivot.append(j)
    free = [j for j in range(15) if j not in pivot]
    assert len(free) == 5
    for vals in product(range(r), repeat=len(free)):
        x = [0]*15
        for j, a in zip(free, vals):
            x[j] = a
        for j, row in zip(pivot, M):
            x[j] = -sum(row[k]*x[k] for k in free) % r
        if all(len(set(x[j:j+5])) == 5 for j in (0, 5, 10)):
            yield tuple(x)


def target_oracle(w):
    # Fix x0=y0=z0=0, so the first row target is zero. The projection
    # determines the other two targets up to a simultaneous scale.
    u = [w[:5].count(i)-w[5:].count(i) for i in range(3)]
    assert w[0] == 0 and all(a % r for a in u)
    vals = [(0,)+x for x in permutations(range(1, r), 4)]
    a, b = (tuple(p.index(i) for i in I) for p in ps[1:])
    for d in (0, 1):
        ts = (0, d, -d*u[1]*pow(u[2], -1, r) % r)
        goals = [ts[i] for i in w]
        for x, y in product(vals, repeat=2):
            z = tuple((goals[i]-x[i]-y[i]) % r for i in I)
            if len(set(z)) != 5:
                continue
            if all((x[j]+y[a[j]]+z[b[j]]) % r == goals[j+5] for j in I):
                for k in range(1, r if d else 2):
                    yield tuple(k*j % r for j in x+y+z)


def count(w):
    A = A_matrix(ps)
    B = delta(A, w)
    assert rank(A, r) == 9 and rank(B, r) == 7 and netrank(A, w, 3, r) == 1
    assert any(mixed(B, (i, (i+1) % 3, (i+2) % 3), r) for i in range(3))
    solutions = list(normalized(B))
    direct = list(target_oracle(w))
    assert len(direct) == len(solutions) and set(direct) == set(solutions)
    actual = 0
    for x in solutions:
        targets = {}
        for j, row in enumerate(A):
            point = None
            for hit, i in zip(row, x):
                if hit:
                    point = E.plus(point, E.points[i])
            assert targets.setdefault(w[j], point) == point
        actual += len(set(targets.values())) == 3
    print('tags', w, 'normalized', len(solutions), 'distinct target values', actual)
    for w0 in (11, 12, 15):
        rho, bases = F(w0, h), all_bases(w0)
        n = ceil(r*rho)
        if n < 5:
            n = 5
        mass = {frozenset(s): sum(k for base, k in bases.items() if len(base) <= n
                                  and set(s) <= set(base))
                for s in combinations(range(r), 5)}
        def shifts(x):
            return sum(mass[frozenset((a+b) % r for a in x)] for b in range(r))
        weight = sum(prod(shifts(x[j:j+5]) for j in (0, 5, 10)) for x in solutions)
        mean = F(weight, N**3*r**3)
        bound = F(n**9, r**3)*rho*(F(1, r)+F(1, n**2))
        assert mean <= bound
        print('threshold', w0, 'cap', n, 'mean over seeds and three fixed draws',
              mean, 'ratio to bound', mean/bound)
    return actual


if __name__ == '__main__':
    count((0, 0, 0, 1, 1, 2, 2, 2, 2, 2))
