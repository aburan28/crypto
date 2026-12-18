"""Exact toy checks for prime-field ECDLP research leads 001–014."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
from math import comb, factorial, prod
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "experiments" / "sat-pdp"))
from pdpsat.ecc import Curve, factorize, is_prime, legendre


def points(curve):
    return [None] + [
        (x, y)
        for x, y in product(range(curve.p), repeat=2)
        if curve.contains((x, y))
    ]


def add_all(curve, terms):
    result = None
    for term in terms:
        result = curve.add(result, term)
    return result


def project(point, p):
    return p if point is None else point[0]


def covariance(curve, sample):
    size = len(sample)
    admissible = set(sample)
    success = sum(
        curve.neg(curve.add(a, b)) in admissible for a, b in product(sample, repeat=2)
    )
    q = Fraction(success, size**2)
    return q * (1 - q) / size**2


def relation_checks(curve):
    p = curve.p
    group = points(curve)
    n = len(group)
    affine = group[1:]
    affine_triples = [
        (a, b, c) for a, b, c in product(affine, repeat=3)
        if curve.add(a, b) == c
    ]
    accepted = []
    for (x, y), (u, v), (w, z) in product(affine, repeat=3):
        dx, dy = u - x, v - y
        if (dx**2 * (x + u + w) - dy**2) % p == 0 and (
            dx * (z + y) - dy * (x - w)
        ) % p == 0:
            accepted.append(((x, y), (u, v), (w, z)))
    assert set(affine_triples) <= set(accepted)
    spurious = set(accepted) - set(affine_triples)
    assert all(a == b and curve.add(a, b) != c for a, b, c in spurious)
    boundary = n**2 - sum(
        a[0] != b[0] for a, b, _ in affine_triples
    )
    print("001 graph, boundary, affine, cleared, spurious:", n**2, boundary,
          len(affine_triples), len(accepted), len(spurious))

    generator = next(a for a in affine if len({curve.mul(i, a) for i in range(n)}) == n)
    sample = [a for a in affine if a[0] <= p // 4]
    null = [
        covariance(curve, candidate)
        for candidate in combinations([curve.mul(i, generator) for i in range(n)], len(sample))
    ]
    print("002 group/window sizes, full, window, matched null mean/min/max:",
          n, len(sample), covariance(curve, group), covariance(curve, sample),
          sum(null) / len(null), min(null), max(null))

    histogram = Counter()
    zero_fibers = defaultdict(list)
    for target in affine:
        values = Counter(
            (a[0] + b[0]) % p for a in affine
            if (b := curve.sub(target, a)) is not None
        )
        histogram.update(values[u] for u in range(p))
        zero_fibers[values[0]].append(target)
    print("003 degree-4 finite fiber histogram; one target per zero-fiber size:", sorted(histogram.items()),
          [(count, targets[0]) for count, targets in sorted(zero_fibers.items())])

    lifts = {x: [g for g in group if project(g, p) == x] for x in range(p + 1)}
    all_x = [x for x, lift in lifts.items() if lift]
    for arity in range(1, 5):
        actual = Counter()
        fixed = Counter()
        for ordered in product(group, repeat=arity):
            if add_all(curve, ordered) is None:
                key = tuple(sorted(project(a, p) for a in ordered))
                actual[key] += 1
                fixed[key] += all(a == curve.neg(a) for a in ordered)
        for multiset in combinations_with_replacement(all_x, arity):
            runs = list(Counter(multiset).items())
            counts = [
                range(m + 1) if len(lifts[x]) == 2 else range(1)
                for x, m in runs
            ]
            predicted = 0
            for choices in product(*counts):
                terms = []
                for count, (x, m) in zip(choices, runs):
                    terms.extend([lifts[x][0]] * (m - count))
                    if count:
                        terms.extend([lifts[x][1]] * count)
                if add_all(curve, terms) is None:
                    predicted += prod(comb(m, k) for k, (_, m) in zip(choices, runs))
            permutations = factorial(arity) // prod(factorial(m) for _, m in runs)
            assert actual[multiset] == permutations * predicted
        print("004 arity, x-multisets, ordered lifts, fixed:", arity, len(actual),
              sum(actual.values()), sum(fixed.values()))

    triples = list(combinations(affine, 3))
    def determinant(a, b, c):
        return ((b[0] - a[0]) * (c[1] - a[1]) - (c[0] - a[0]) * (b[1] - a[1])) % p
    singular = [r for r in triples if determinant(*r) == 0]
    zero_sum = [r for r in triples if add_all(curve, r) is None]
    assert singular == zero_sum
    print("005 triples, singular, zero-sum:", len(triples), len(singular), len(zero_sum))

    def section_rank(target):
        basis = {}
        for a, b in product(group, repeat=2):
            c = curve.sub(target, curve.add(a, b))
            coords = [(0, 1, 0) if g is None else (*g, 1) for g in (a, b, c)]
            row = [prod(terms) % p for terms in product(*coords)]
            for j, value in enumerate(row):
                if not value:
                    continue
                if j not in basis:
                    basis[j] = [x * pow(value, -1, p) % p for x in row]
                    break
                row = [(x - value*y) % p for x, y in zip(row, basis[j])]
        return len(basis)

    targets = [generator, curve.mul(3, generator)]
    ranks = [section_rank(target) for target in targets]
    assert ranks == [27, 27]
    print("006 order, targets, trilinear section ranks:", n, targets, ranks)


def projection_checks(curve):
    for c in (curve, Curve(13, -1, 0)):
        p, a, b = c.p, c.a, c.b
        fibers = Counter()
        for u in range(p):
            roots = [x for x in range(p) if (
                x**4 - 2*a*x**2 - 8*b*x + a*a - 4*u*c.rhs(x)
            ) % p == 0]
            repeated = [x for x in roots if (
                4*x**3 - 4*a*x - 8*b - 4*u*(3*x*x+a)
            ) % p == 0]
            if not c.rhs(u):
                assert roots == repeated
                assert len(roots) in (0, 2)
            else:
                assert not repeated
            fibers[not c.rhs(u), len(roots), len(repeated)] += 1
        print("007 curve and (branch target, rational roots, repeated):", c, sorted(fibers.items()))

    p = curve.p
    d = next(i for i in range(1, p) if legendre(i, p) == -1)
    twist = Curve(p, curve.a*d**2, curve.b*d**3)
    pair_types = Counter()
    for x, y in combinations([x for x in range(p) if curve.rhs(x)], 2):
        sx, sy = legendre(curve.rhs(x), p), legendre(curve.rhs(y), p)
        d2 = pow(y - x, 2, p)
        center = (curve.rhs(x) + curve.rhs(y)) * pow(d2, -1, p) - x - y
        discr_half_sq = 4 * curve.rhs(x) * curve.rhs(y) * pow(d2, -2, p)
        roots = {z for z in range(p) if ((z - center)**2 - discr_half_sq) % p == 0}
        assert len(roots) == 1 + sx * sy
        if sx == sy:
            model, scale = (curve, 1) if sx == 1 else (twist, d)
            a = model.lift_x(scale*x % p)
            b = model.lift_x(scale*y % p)
            group_values = {
                model.add(a, sign)[0] * pow(scale, -1, p) % p for sign in (b, model.neg(b))
            }
            assert roots == group_values
        pair_types[(sx, sy, len(roots))] += 1
    print("008 (Legendre x, Legendre y, rational fibers):", sorted(pair_types.items()))

    for c in (curve, Curve(13, -1, 0), Curve(17, -1, 0)):
        group = points(c)
        hgroup = [a for a in group if c.mul(2, a) is None]
        pairs = {frozenset((a, c.neg(a))) for a in group}
        fixed_counts = [
            sum(frozenset(c.add(a, shift) for a in pair) == pair for pair in pairs)
            for shift in hgroup
        ]
        twice = {c.mul(2, a) for a in group}
        predicted = (len(group) + len(hgroup)) // 2 + len(hgroup) // 2 * (
            len(set(hgroup) & twice) - 1
        )
        orbit_count = {
            frozenset(frozenset(c.add(a, shift) for a in pair) for shift in hgroup)
            for pair in pairs
        }
        assert predicted == sum(fixed_counts) == len(hgroup) * len(orbit_count)
        print("009 curve, group, 2-torsion, fixed by shifts, orbits:",
              c, len(group), len(hgroup), fixed_counts, len(orbit_count))

    for c in (curve, Curve(13, -1, 0), Curve(17, -1, 0)):
        affine = points(c)[1:]
        def collisions(values):
            return sum(m * m for m in Counter(values).values()) + 1
        x_collisions = collisions([x for x, _ in affine])
        y_collisions = [collisions([(y + s*x) % c.p for x, y in affine]) for s in range(c.p)]
        print("010 curve, x, y, y+s*x (s ascending):", c, x_collisions,
              y_collisions[0], y_collisions)


def class_catalog(p):
    classes = {}
    for a, b in product(range(p), repeat=2):
        if (4 * a**3 + 27 * b**2) % p:
            key = min((pow(u, 4, p)*a % p, pow(u, 6, p)*b % p) for u in range(1, p))
            classes[key] = classes.get(key, 0) + 1
    return [(Curve(p, *key), weight) for key, weight in sorted(classes.items())]


def family_checks():
    deltas = []
    for p, pos_trace in ((5, 2), (13, 6), (29, 10), (53, 14)):
        catalog = [(c, points(c)) for c, _ in class_catalog(p)]
        for trace in (pos_trace, -pos_trace):
            rows = [
                (c.a, c.b, sum(a is None or a[1] == 0 for a in group),
                 sum(a is not None and a[0] <= p // 4 for a in group))
                for c, group in catalog if len(group) == p + 1 - trace
            ]
            assert sorted(h for _, _, h, _ in rows) == [2, 4]
            windows = {h: window for _, _, h, window in rows}
            deltas.append(Fraction(windows[4] - windows[2], p - trace))
            print("011 field, trace, (a,b,2-torsion size,window) rows:", p, trace, rows)
    observed = abs(sum(deltas))
    perm = [abs(sum(x*y for x, y in zip(deltas, signs))) for signs in product((-1, 1), repeat=len(deltas))]
    print("011 absolute sum of contrasts and exact permutation p:", observed,
          Fraction(sum(x >= observed for x in perm), len(perm)))
    paired = [a + b for a, b in zip(deltas[::2], deltas[1::2])]
    blocked = [abs(sum(x*y for x, y in zip(paired, signs))) for signs in product((-1, 1), repeat=len(paired))]
    print("011 exact permutation p with paired twists:",
          Fraction(sum(x >= observed for x in blocked), len(blocked)))

    for p in (17, 23, 29):
        d = next(x for x in range(1, p) if legendre(x, p) == -1)
        outcome = Counter()
        for c, _ in class_catalog(p):
            twist = Curve(p, c.a*d**2, c.b*d**3)
            group, tgroup = points(c), points(twist)
            r, tr = max(factorize(len(group))), max(factorize(len(tgroup)))
            if len(group) <= len(tgroup) or r != tr or r <= 2:
                continue
            subgroup = [a for a in group if a is not None and c.mul(r, a) is None]
            tsubgroup = [a for a in tgroup if a is not None and twist.mul(r, a) is None]
            if len(subgroup) != r - 1 or len(tsubgroup) != r - 1:
                continue
            wx = sum(a[0] <= p // 4 for a in subgroup)
            wx_twist = sum((a[0] * pow(d, -1, p)) % p <= p // 4 for a in tsubgroup)
            outcome[(r, len(group)//r, len(tgroup)//r, Fraction(wx - wx_twist, r - 1))] += 1
        print("012 p, (r, cofactor, twist cofactor, normalized difference):", p, sorted(outcome.items()))

    for p in (11, 13, 17):
        deltas = []
        for c, _ in class_catalog(p):
            group = points(c)
            if not is_prime(len(group)) or len(group) == 2:
                continue
            width = p//4 + 1
            count = sum(a is not None and a[0] < width for a in group)
            chars = sum(legendre(c.rhs(x), p) for x in range(width))
            assert count == width + chars
            delta = count - Fraction(width * (len(group) - 1), p)
            total_chars = sum(legendre(c.rhs(x), p) for x in range(p))
            assert delta == chars - Fraction(width * total_chars, p)
            deltas.append((delta, c.a, c.b, len(group), count))
        if deltas:
            print("013 p, classes, least/greatest centered window error:", p,
                  len(deltas), min(deltas), max(deltas))

    p = 13
    catalog = [(c, w, points(c)) for c, w in class_catalog(p)]
    by_j = Counter()
    for c, w, _ in catalog:
        j = 1728 * 4*c.a**3 * pow(4*c.a**3 + 27*c.b**2, -1, p) % p
        by_j[j] += w
    assert set(by_j.values()) == {p - 1}
    for name, predicate in (
        ("prime group order", lambda g: is_prime(len(g))),
        ("trace zero", lambda g: len(g) == p + 1),
        ("full rational 2-torsion", lambda g: sum(a is None or a[1] == 0 for a in g) == 4),
    ):
        hits = [w for _, w, g in catalog if predicate(g)]
        print("014 statistic, uniform coefficients, uniform classes:", name,
              Fraction(sum(hits), p*(p-1)), Fraction(len(hits), len(catalog)))


if __name__ == "__main__":
    fixture = Curve(11, 1, 1)
    relation_checks(fixture)
    projection_checks(fixture)
    family_checks()
