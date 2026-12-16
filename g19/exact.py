"""Exhaustive seed aggregation and independent scalar-index pair oracle."""
from collections import Counter
from fractions import Fraction as F
from itertools import product, permutations, combinations_with_replacement
from math import comb, factorial
from weighted import Curve, Table, key, symmetry, merged, netrank, rank

E = Curve(5, 2, 1, 7)
codes = tuple(key(E, p) for p in E.points)
r, h = E.r, 17
seeds = h*(h-1)


def experiment(K, w):
    rho = F(w, h)
    pi = F(w*(w-1), seeds)
    colors = tuple(c % K for c in codes)
    slots = [tuple(i for i in range(r) if colors[i] == k) for k in range(K)]
    counts = Counter({(): 1})
    for slot in slots:
        local = Counter(tuple(i for i in slot if (a*codes[i]+b) % h < w)
                        for a in range(1, h) for b in range(h))
        counts = Counter({x+y: c*d for x, c in counts.items() for y, d in local.items()})
    total = seeds**K
    assert sum(counts.values()) == total
    sizes = Counter()
    for x, a in counts.items():
        sizes[len(x)] += a
    L = rho*r
    mean = F(sum(n*a for n, a in sizes.items()), total)
    var = sum((n-L)**2*a for n, a in sizes.items())/total
    assert mean == L and var <= mean
    print('K w', K, w, 'bucket sizes', list(map(len, slots)), 'seed arrays', total,
          'mean/var', mean, var)
    # All good ordered tuples in the unfiltered group are enumerated here.
    ts = [t for t in product(range(r), repeat=3) if len({colors[i] for i in t}) == 3]
    alpha = F(len(ts), r**3)
    print('alpha', alpha)
    for weights in ((1, 1, 1), (1, 1, 2), (1, 2, 4), (1, 2, 3), (1, -1, 2)):
        J = symmetry(weights, r)
        cov = first = second = rows2 = 0
        for pts, a in counts.items():
            tab = Table(E, pts, [colors[i] for i in pts], weights)
            cov += a*len(tab.fibers)
            first += a*tab.rows
            rows2 += a*tab.rows**2
            second += a*sum(len(f)**2 for f in tab.fibers.values())
        mu, moment, support = (F(z, total*r) for z in (first, second, cov))
        x = L**3/(r*J)
        eta = sum(F(comb(3, j)**2*factorial(j), 1)/L**j for j in range(4))
        assert mu == alpha*x and moment <= mu+eta*x*x
        assert F(rows2, total*r*r) <= eta*x*x
        assert mu**2/moment <= support <= mu
        # Count without constructing a list. Combine equivalent ordered
        # tuples into one coefficient vector before pairing them.
        words = {}
        for t in ts:
            coeff = tuple(sum(a for a, j in zip(weights, t) if j == i) % r
                          for i in range(r))
            words[coeff] = (sum(a*j for a, j in zip(weights, t)) % r, set(t))
        assert len(words)*J == len(ts)
        oracle = F(0)
        for (a, X), (b, Y) in product(words.values(), repeat=2):
            if a == b:
                cnt = Counter(colors[i] for i in X | Y)
                assert max(cnt.values()) <= 2
                oracle += rho**sum(v == 1 for v in cnt.values())*pi**sum(v == 2 for v in cnt.values())
        assert oracle/r == moment
        print(weights, 'J', J, 'moments', mu, moment, 'coverage', support)


def quotient_control():
    # Abstract additive group of order ten projected onto order five.
    # Distinct preimages of one point can occur in the same tuple.
    N, p, K, w = 10, 5, 4, 5
    sets = Counter({(): 1})
    for k in range(K):
        hist = Counter(tuple(i for i in range(k, N, K) if (a*i+b) % h < w)
                       for a in range(1, h) for b in range(h))
        sets = Counter({s+z: v*t for s, v in sets.items() for z, t in hist.items()})
    first = second = hit = repeated = 0
    for s, v in sets.items():
        out = Counter()
        for a, b in product(s, repeat=2):
            if a % K == b % K:
                continue
            img = (2*(a+2*b)) % N
            assert img % 2 == 0 and img//2 == (a+2*b) % p
            out[img] += 1
            repeated += v*int(a % p == b % p)
        first += v*sum(out.values())
        second += v*sum(t*t for t in out.values())
        hit += v*len(out)
    L = F(w*N, h)
    alpha = 1-sum(F(len(range(k, N, K)), N)**2 for k in range(K))
    x = L**2/p
    den = seeds**K*p
    assert repeated and F(first, den) == alpha*x
    assert F(second, den) <= alpha*x+x*x*(1+4/L+2/L**2)
    assert first**2 <= hit*second
    print('order 10 to 5, repeated images present, moments and coverage',
          F(first, den), F(second, den), F(hit, den))


def random_weights():
    # All vectors including zeros. Every two distinct ordered tuples
    # have the same collision probability over random weights.
    pts = (0, 1, 2, 4)
    ts = list(product(pts, repeat=3))
    collision = cover = 0
    for a in product(range(r), repeat=3):
        hist = Counter(sum(x*y for x, y in zip(a, t)) % r for t in ts)
        cover += len(hist)
        collision += sum(z*z for z in hist.values())
    N = len(ts)
    assert F(collision, r**3) == N+F(N*(N-1), r)
    assert F(cover, r**4) >= F(N, r+N-1)
    print('unrestricted weights', r**3, 'ordered tuples', N,
          'mean collision pairs', F(collision, r**3), 'coverage', F(cover, r**4))


def rank_controls():
    # Same point, two positions. A signed pair can vanish on merging.
    v = merged((0, 0), (1, -1), 1, r)
    assert v == (0,) and netrank([v], [0], 1, r) == 1
    assert merged((0, 0, 0), (1, 2, 4), 1, r) == (0,)
    assert merged((0, 0, 0), (1, 2, 4), 1, 13) == (7,)
    assert rank([merged(t, (1, -1), 3, r) for t in permutations(range(3), 2)], r) == 2
    # Equal weights, two permutations. With one tag this is neutral.
    twins = [merged(t, (1, 1), 2, r) for t in ((0, 1), (1, 0))]
    assert netrank(twins, [0, 0], 1, r) == 0 and netrank(twins, [0, 1], 2, r) == 1
    # Every 3-target stream on this table. Enumerate all combinations of
    # one available vector per nonempty tag. Separately check explicit
    # coefficient cancellation. Point values can repeat on fresh tags.
    tab = Table(E, (0, 1, 2, 4), (0, 1, 2, 3), (1, 2, 4))
    stats = Counter()
    for seq in product(E.points, repeat=3):
        choices = [tab.fibers[p] for p in seq if p in tab.fibers]
        flags = set()
        for rows in product(*choices):
            k = len(rows)
            g = netrank(rows, list(range(k)), k, r)
            if g:
                stats['dependent_choices'] += 1
            flags.add(bool(g))
            assert g == k-rank(rows, r)
        if True in flags:
            stats['offline_hit'] += 1
        if flags == {False, True}:
            stats['choice_matters'] += 1
    # Independent kernel enumeration on first witnesses, including repeated target values.
    n = checked = 0
    representatives = [f[0] for f in tab.fibers.values()]
    for rows in combinations_with_replacement(representatives, 3):
        kernel = [a for a in product(range(r), repeat=3)
                  if all(sum(x*y for x, y in zip(a, v)) % r == 0 for v in zip(*rows))]
        g = netrank(rows, range(3), 3, r)
        assert len(kernel) == r**g
        if g:
            good = sum(any(sum(x*y for x, y in zip(a, b)) % r for a in kernel)
                       for b in product(range(r), repeat=3))
            assert good == r**3-r**(3-g)
            n += 1
        checked += 1
    print('repeats/zero/neutral passed, streams', r**3, 'choice tests', dict(stats),
          'direct kernels', checked, 'nontrivial', n)
    assert stats['choice_matters'] and n


if __name__ == '__main__':
    for v in ((4, 7), (8, 10)):
        experiment(*v)
    quotient_control()
    random_weights()
    rank_controls()
