#!/usr/bin/env python3
"""Replay exact small-prime controls for leads 015–020, 023, 026, and 027."""

from fractions import Fraction
from itertools import permutations
from math import isqrt


def is_prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))


class Field:
    def __init__(self, p):
        self.p = p
        self.roots = {x: [] for x in range(p)}
        for y in range(p):
            self.roots[y * y % p].append(y)
        self.chi = {x: len(self.roots[x]) - 1 for x in range(p)}

    def smooth(self, a, b):
        return (4 * a**3 + 27 * b*b) % self.p != 0

    def classes(self):
        """Choose the lexicographically first short model in each scale orbit."""
        p = self.p
        seen = set()
        for a in range(p):
            for b in range(p):
                if (a, b) in seen or not self.smooth(a, b):
                    continue
                seen.update((a * u**4 % p, b * u**6 % p) for u in range(1, p))
                yield a, b

    def points(self, a, b):
        return [None] + [
            (x, y)
            for x in range(self.p)
            for y in self.roots[(x**3 + a*x + b) % self.p]
        ]

    def add(self, a, point, other):
        if point is None:
            return other
        if other is None:
            return point
        p = self.p
        x, y = point
        u, v = other
        if x == u and (y + v) % p == 0:
            return None
        if x == u:
            slope = (3*x*x + a) * pow(2*y, -1, p) % p
        else:
            slope = (v - y) * pow(u - x, -1, p) % p
        w = (slope*slope - x - u) % p
        return w, (slope * (x - w) - y) % p

    def multiply(self, a, point, scalar):
        out = None
        while scalar:
            if scalar % 2:
                out = self.add(a, out, point)
            point = self.add(a, point, point)
            scalar //= 2
        return out

    def score(self, points):
        return Fraction(sum(self.chi[point[0]] for point in points if point), len(points))

    def subgroups(self, a, points, r):
        found = set()
        for point in points[1:]:
            if point not in found and self.multiply(a, point, r) is None:
                subgroup = frozenset(self.multiply(a, point, k) for k in range(r))
                assert len(subgroup) == r
                found.update(subgroup)
                yield subgroup

    def automorphisms(self, a, b):
        return [
            u for u in range(1, self.p)
            if (a * (u**4 - 1)) % self.p == (b * (u**6 - 1)) % self.p == 0
        ]


def automorphism_controls():
    for special in (0, 1):
        for p in (13, 37, 61, 73, 97, 109, 157):
            field = Field(p)
            matched = {}
            for a, b in field.classes():
                if (a, b)[1 - special] == 0:
                    continue
                points = field.points(a, b)
                for r in range(5, len(points) + 1):
                    if is_prime(r) and len(points) % r == 0 and len(points) % (r*r) != 0:
                        tagged = "special" if (a, b)[special] == 0 else "generic"
                        matched.setdefault((len(points), r), {}).setdefault(tagged, (a, b))
            pairs = next(((n, r, pair) for (n, r), pair in matched.items() if len(pair) == 2), None)
            if pairs is None:
                continue
            n, r, pair = pairs
            for tag, (a, b) in sorted(pair.items()):
                subgroup, = field.subgroups(a, field.points(a, b), r)
                units = field.automorphisms(a, b)
                assert all(
                    len({(x*u*u % p, y*u**3 % p) for u in units}) == len(units)
                    for x, y in subgroup - {None}
                )
                print("015", p, n, r, tag, (a, b), len(units), (r - 1) // len(units))
            break
        else:
            raise AssertionError("No matched special and generic classes")


def isogeny_graph(p, t):
    field = Field(p)
    models = {}
    scores = {}
    for a, b in field.classes():
        points = field.points(a, b)
        if len(points) != p + 1 - t:
            continue
        scores[a, b] = field.score(points)
        models.update(
            ((a * u**4 % p, b * u**6 % p), (a, b)) for u in range(1, p)
        )
    edges = {}
    for a, b in scores:
        neighbors = []
        for x in range(p):
            if (x**3 + a*x + b) % p:
                continue
            a2 = -6*x
            b2 = 9*x*x - 4*(3*x*x + a)
            short_a = (b2 - a2*a2 * pow(3, -1, p)) % p
            short_b = (2*a2**3 * pow(27, -1, p) - a2*b2 * pow(3, -1, p)) % p
            neighbors.append(models[short_a, short_b])
        edges[a, b] = neighbors
    assert all(edges[b].count(a) == edges[a].count(b) for a in edges for b in edges[a])
    top = sorted(a for a in edges if len(edges[a]) == 3)
    bottom = sorted(a for a in edges if len(edges[a]) == 1)
    assert len(top) == len(bottom) == 5 and len(edges) == 10
    assert all(len([b for b in edges[a] if b in top]) == 2 for a in top)
    paired_bottom = [next(b for b in edges[a] if b in bottom) for a in top]
    assert len(set(paired_bottom)) == len(bottom)
    return scores, top, paired_bottom


def volcano_controls():
    for p, t in ((83, 12), (191, 24)):
        scores, top, bottom = isogeny_graph(p, t)
        upper = [scores[a] for a in top]
        lower = [scores[a] for a in bottom]
        upper_mean = sum(upper) / len(upper)
        lower_mean = sum(lower) / len(lower)
        print("017", p, top, list(map(str, upper)), bottom, list(map(str, lower)),
              str(upper_mean), str(lower_mean))
        if p == 83:
            def covariance(matches):
                return sum(
                    (u - upper_mean) * (v - lower_mean) for u, v in zip(upper, matches)
                ) / len(upper)

            observed = covariance(lower)
            null = [covariance(match) for match in permutations(lower)]
            assert sum(null) == 0
            print("016", str(observed), sum(abs(value) >= abs(observed) for value in null),
                  len(null))


def generator_weights():
    field = Field(5)
    models = {
        r: next((a, b) for a, b in field.classes() if len(field.points(a, b)) == r)
        for r in (5, 7)
    }
    print("018", models, [str(Fraction(r - 1, 10)) for r in models])


def dispersion_controls():
    rows = []
    for p in filter(is_prime, range(17, 60)):
        field = Field(p)
        ordinary = []
        supersingular = []
        r = max((r for r in range(3, p + 2)
                 if is_prime(r) and (p + 1) % r == 0 and (p + 1) % (r*r) != 0),
                default=0)
        if r == 0:
            continue
        for a, b in field.classes():
            points = field.points(a, b)
            if len(points) % r or len(points) % (r*r) == 0:
                continue
            subgroup, = field.subgroups(a, points, r)
            result = supersingular if len(points) == p + 1 else ordinary
            result.append(field.score(subgroup))
        if ordinary and supersingular:
            mean = sum(ordinary) / len(ordinary) - sum(supersingular) / len(supersingular)
            rows.append((p, r, len(ordinary), len(supersingular), mean))
    print("019", [(*row[:4], str(row[4])) for row in rows])
    differences = [row[4] for row in rows]
    observed = abs(sum(differences))
    distribution = [Fraction(0)]
    for d in differences:
        distribution = [total + sign*d for total in distribution for sign in (-1, 1)]
    print("019 signs", str(sum(differences) / len(differences)),
          sum(abs(value) >= observed for value in distribution), len(distribution))


def exceptional_sets():
    for p in (5, 7, 11, 13, 17, 19, 37, 61):
        field = Field(p)
        counts = [0, 0, 0]
        for a in range(p):
            for b in range(p):
                if field.smooth(a, b):
                    counts[0] += 1
                    counts[1] += any((x**3 + a*x + b) % p == 0 for x in range(p))
                    counts[2] += len(field.automorphisms(a, b)) > 2
        assert counts == [
            p*(p - 1),
            (p - 1)*(2*p - 1)//3,
            (p - 1)*(int(p % 3 == 1) + int(p % 4 == 1)),
        ]
        print("020", p, counts)


def specializations():
    torsion = {}
    for p in filter(is_prime, range(5, 60)):
        if p == 31:
            continue
        field = Field(p)
        rational_count = 1 + sum(y == 0 for _, y in field.points(1, 1)[1:])
        torsion.setdefault(rational_count, p)
    assert set(torsion) == {1, 2, 4}
    print("023", sorted(torsion.items()))

    p = 7
    field = Field(p)
    smooth = [None] + [(x, y) for x in range(p) for y in field.roots[(x**3 + x*x + 1) % p]]
    nodal = [None] + [(x, y) for x in range(1, p) for y in field.roots[(x**3 + x*x) % p]]
    assert (0, 1) in smooth and (p - 1, p - 1) in smooth and (p - 1, 0) in nodal
    assert len(nodal) == p - 1
    print("026", len(smooth), len(nodal))

    for p in (5, 7, 11):
        field = Field(p)
        point = (3 % p, 5 % p)
        points = field.points(0, -2)
        assert point in points
        order = next(k for k in range(1, len(points) + 1)
                     if field.multiply(0, point, k) is None)
        print("027", p, len(points), order, field.add(0, point, point))


def main():
    automorphism_controls()
    volcano_controls()
    generator_weights()
    dispersion_controls()
    exceptional_sets()
    specializations()


if __name__ == "__main__":
    main()
