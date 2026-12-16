"""Direct rank detector controls and exact Fourier-bound challenges."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import permutations, product
from math import ceil
from types import SimpleNamespace
from toy import E, r, h, N, all_bases, normalized, ps
from census import A_matrix, delta, rank, netrank
from fibers import Curve
from holdout import triples


def plant(E, x, tag, active):
    A = A_matrix(ps)
    assert rank(A, E.r) == 9
    pool = defaultdict(list)
    seq = {}
    for row, j in zip(A, tag):
        point = None
        for v, k in zip(row, x):
            if v:
                point = E.plus(point, E.points[k])
        assert seq.setdefault(j, point) == point
        pool[point].append(row)
    assert len(seq) == len(pool) == 3
    tab = SimpleNamespace(E=E, fibers=pool)
    obs = triples(tab, list(seq.values()))
    assert obs['support_'+str(active)] == 1
    assert netrank(A, tag, 3, E.r) == int(active != 0)
    print('selected ten rows, order', E.r, 'tags', tag, 'active', active,
          'fiber sizes', list(map(len, pool.values())), 'passes', dict(obs))


def planted():
    tag = (0, 0, 0, 1, 1, 2, 2, 2, 2, 2)
    A = A_matrix(ps)
    def distinct(x):
        return len({sum(a*b for a, b in zip(row, x)) % r for row in A}) == 3
    # Pick translations actually supported by independent threshold-eleven lists.
    choices = all_bases(11)
    for x in normalized(delta(A, tag)):
        if not distinct(x):
            continue
        def fit(z):
            for k in range(r):
                v = tuple((b+k) % r for b in z)
                if choices[tuple(sorted(v))]:
                    return v
        sets = [fit(x[i:i+5]) for i in range(0, 15, 5)]
        if all(sets):
            plant(E, sum(sets, ()), tag, 3)
            break
    else:
        raise AssertionError('no point control')
    small = Curve(7, 1, 1, 5)
    for perm in permutations(range(5)):
        z = tuple((a+3*i) % 5 for i, a in enumerate(perm))
        if len(set(z)) == 3:
            x = perm+tuple(range(5))+tuple(2*i % 5 for i in range(5))
            plant(small, x, z+z, 0)
            break
    else:
        raise AssertionError('no neutral control')


def block(D, w, n):
    out = Counter()
    for base, weight in D.items():
        if len(base) <= n:
            for x in product(base, repeat=len(w)):
                out[sum(a*b for a, b in zip(w, x)) % r] += weight
    return out


def check():
    words = ((1, -1), (1, 1, -2), (1, 2, -1, -2))
    for t in (3, 7, 11, 15):
        D = all_bases(t)
        assert sum(D.values()) == N
        n = ceil(F(t*r, h))
        # Direct autocorrelations prove the exact uncapped second moment at
        # every nonzero frequency, since all nonzero differences have equal mass.
        c = block(D, words[0], r)
        assert c[0] == N*F(t*r, h)
        assert all(c[i] == r*t*(t-1) for i in range(1, r))
        dist = {a: block(D, a, n) for a in words}
        count, worst = 0, F(0)
        for k in range(2, 5):
            for pattern in product(words, repeat=k):
                hist = [1]+[0]*(r-1)
                for w in pattern:
                    hist = [sum(hist[(i-j) % r]*dist[w][j] for j in range(r)) for i in range(r)]
                d = sum(map(len, pattern))
                bound = n**d*(F(1, r)+F(1, n**k))
                worst = max(worst, F(max(hist), N**k)/bound)
                count += r
        assert 0 < worst <= 1
        # Maximize the shift *after* the sets are chosen, including dense rows.
        peaks = []
        for a, b in ((words[0], words[0]), (words[1], words[2])):
            left = {s: block({s: 1}, a, n) for s in D}
            right = {s: block({s: 1}, b, n) for s in D}
            numerator = 0
            for s, x in left.items():
                for z, y in right.items():
                    hist = Counter()
                    for i, v in x.items():
                        for j, u in y.items():
                            hist[(i+j) % r] += v*u
                    numerator += D[s]*D[z]*max(hist.values(), default=0)
            ratio = F(numerator, N*N*n**(len(a)+len(b)))/(F(1, r)+F(1, n**2))
            assert ratio <= 1
            peaks.append(str(ratio))
        print('threshold', t, 'cap', n, 'equations including shifts', count,
              'max ratio to bound', worst, 'adaptive ratios', peaks)
    # Identical affine seeds on the abstract order-thirteen additive
    # group with identity code produce identical progressions of length four.
    p, n = 13, 4
    D = Counter(tuple(i for i in range(p) if (a*i+b) % p < n)
                for a in range(1, p) for b in range(p))
    freq = Counter()
    shared = 0
    for base, wt in D.items():
        hist = Counter((a-b) % p for a, b in product(base, repeat=2))
        freq.update({k: v*wt for k, v in hist.items()})
        shared += wt*sum(v*v for v in hist.values())
    indep = F(sum(v*v for v in freq.values()), sum(D.values())**2)
    joint = F(shared, sum(D.values()))
    bound = F(n**4, p)+n*n
    assert indep <= bound < joint
    print('two differences, independent', indep, 'bound', bound, 'shared', joint)


if __name__ == '__main__':
    planted()
    check()
