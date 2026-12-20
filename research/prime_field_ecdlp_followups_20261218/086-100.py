"""Replay synthetic checks for leads 086 through 100 with Python's stdlib."""

from collections import Counter
from itertools import product
from math import comb, erfc, exp, isqrt, log, sqrt
from random import Random
from statistics import mean
from timeit import repeat
import sys


def slope(xs, ys):
    center_x, center_y = mean(xs), mean(ys)
    return sum((x - center_x) * (y - center_y) for x, y in zip(xs, ys)) / sum(
        (x - center_x) ** 2 for x in xs
    )


def censoring():
    rng = Random(86)
    xs = list(range(8, 17))
    sigma, limit = 0.55, 7.75
    records = [(x, 0.5 * x + rng.gauss(0, sigma)) for x in xs for _ in range(64)]
    complete = [(x, y) for x, y in records if y <= limit]
    censored = Counter(x for x, y in records if y > limit)
    sums = {x: sum(y for t, y in complete if t == x) for x in xs}
    counts = Counter(x for x, _ in complete)
    squares = sum(y * y for _, y in complete)

    def loss(intercept, exponent):
        result = squares
        for x in xs:
            center = intercept + x * exponent
            result += counts[x] * center ** 2 - 2 * center * sums[x]
        result /= 2 * sigma ** 2
        for x, count in censored.items():
            survival = erfc((limit - intercept - x * exponent) / (sigma * sqrt(2))) / 2
            if survival == 0:
                return float("inf")
            result -= count * log(survival)
        return result

    intercept, exponent = 0.0, 0.5
    for delta in (0.025, 0.005, 0.001, 0.0002):
        intercept, exponent = min(
            ((intercept + delta * i, exponent + delta * j)
             for i in range(-20, 21) for j in range(-20, 21)),
            key=lambda candidate: loss(*candidate),
        )
    print("086", len(complete), len(records), round(slope(*zip(*complete)), 4),
          round(exponent, 4), [censored[x] for x in xs])


def finite_size():
    rng = Random(87)
    for xs in (range(8, 12), range(8, 24), range(20, 24)):
        runs = 2000
        hits = 0
        for _ in range(runs):
            base = [0.5 * x + rng.gauss(0, 0.15) for x in xs]
            shifted = [0.5 * x + 3.5 * exp(-x / 8) + rng.gauss(0, 0.15) for x in xs]
            hits += slope(xs, base) - slope(xs, shifted) >= 0.08
        print("087", min(xs), max(xs), hits, runs)


def points(p, a, b):
    roots = {}
    for y in range(p):
        roots.setdefault(y * y % p, []).append(y)
    return [None] + [(x, y) for x in range(p)
                     for y in roots.get((x ** 3 + a * x + b) % p, [])]


def add(p, a, left, right):
    if left is None:
        return right
    if right is None:
        return left
    x, y = left
    u, v = right
    if x == u and (y + v) % p == 0:
        return None
    numerator, denominator = ((3 * x * x + a), 2 * y) if left == right else (v - y, u - x)
    gradient = numerator * pow(denominator, -1, p) % p
    w = (gradient ** 2 - x - u) % p
    return w, (gradient * (x - w) - y) % p


def multiple(p, a, n, point):
    acc = None
    for _ in range(n):
        acc = add(p, a, acc, point)
    return acc


def batch_inverse(values, p):
    prefix = [values[0]]
    for value in values[1:]:
        prefix.append(prefix[-1] * value % p)
    inverse = pow(prefix[-1], -1, p)
    result = [0] * len(values)
    for i in range(len(values) - 1, 0, -1):
        result[i] = inverse * prefix[i - 1] % p
        inverse = inverse * values[i] % p
    result[0] = inverse
    return result


def normalize(p, a, b, point):
    """Canonicalize a marked short Weierstrass model under unit scaling."""
    x, y = point
    return min((a * u ** 4 % p, b * u ** 6 % p, x * u * u % p, y * u ** 3 % p)
               for u in range(1, p))


def assurance(prime_subgroup, order_certified, on_curve):
    facts = (prime_subgroup, order_certified, on_curve)
    if False in facts:
        return "contradicted"
    if None in facts:
        return "unknown"
    return "certified"


def rare_flag_coverage(n, chance):
    pmf = [comb(n, i) * chance ** i * (1 - chance) ** (n - i) for i in range(n + 1)]
    exact, wald = 0.0, 0.0
    for i, probability in enumerate(pmf):
        if sum(pmf[:i + 1]) >= 0.025 and sum(pmf[i:]) >= 0.025:
            exact += probability
        freq = i / n
        radius = 1.96 * sqrt(freq * (1 - freq) / n)
        if freq - radius <= chance <= freq + radius:
            wald += probability
    return exact, wald


def is_prime(n):
    return n > 1 and all(n % i for i in range(2, isqrt(n) + 1))


def applicable(p, a, b, r, point):
    if not is_prime(p) or p <= 3 or (4 * a ** 3 + 27 * b * b) % p == 0:
        return False, None
    curve = points(p, a, b)
    anomalous = len(curve) == p
    if (not is_prime(r) or point is None or point not in curve
            or multiple(p, a, r, point) is not None):
        return anomalous, None
    embedding_degree = next((k for k in range(1, 5) if pow(p, k, r) == 1), None)
    return anomalous, embedding_degree


def j_invariant(p, a, b):
    discriminant_term = (4 * a ** 3 + 27 * b ** 2) % p
    return 1728 * 4 * a ** 3 * pow(discriminant_term, -1, p) % p


def finite_field_checks():
    p, a, b = 17, 2, 2
    curve = points(p, a, b)
    assert len(curve) == 19
    first = curve[1]
    zero_x = sum(point[0] == 0 for point in curve[1:])
    print("088", first, zero_x, len(curve) - 1)

    values = list(range(1, 9))
    inverses = batch_inverse(values, p)
    assert inverses == [pow(value, -1, p) for value in values]
    assert all(value * inverse % p == 1 for value, inverse in zip(values, inverses))
    print("089", inverses)
    if "--timing" in sys.argv:
        def individual():
            return [pow(value, -1, p) for value in values]

        for method in (individual, lambda: batch_inverse(values, p)):
            times = sorted(repeat(method, number=10000, repeat=7))
            print("089 timing", round(times[3] * 100, 3), "microseconds per batch")

    scaled_records = [(a * u ** 4 % p, b * u ** 6 % p,
                       (first[0] * u * u % p, first[1] * u ** 3 % p))
                      for u in range(1, p)]
    canonical = {normalize(p, a1, b1, point) for a1, b1, point in scaled_records}
    assert len(canonical) == 1
    print("090", len(set(scaled_records)), canonical.pop())

    fixtures = [(5, 0, 0, 6, 5, (1, 1)), (17, 2, 2, 18, 19, first),
                (17, 2, 2, 19, 17, first)]
    outcomes = []
    for q, aa, bb, claimed, rr, point in fixtures:
        members = points(q, aa, bb)
        outcomes.append((bool((4 * aa ** 3 + 27 * bb * bb) % q), len(members) == claimed,
                         is_prime(rr) and point in members and multiple(q, aa, rr, point) is None))
    assert outcomes == [(False, True, True), (True, False, True), (True, True, False)]
    print("091", outcomes)

    montgomery = [None] + [(u, v) for u, v in product(range(p), repeat=2)
                           if (v * v - u ** 3 - u * u - u) % p == 0]
    shift = pow(3, -1, p)
    wa, wb = (1 - shift * shift * 3) % p, (2 * shift ** 3 - shift) % p
    short = points(p, wa, wb)
    transported = {None if pt is None else ((pt[0] + shift) % p, pt[1])
                   for pt in montgomery}
    assert transported == set(short)
    exceptions, orders = [], []
    r = max(r for r in range(2, len(short) + 1) if is_prime(r) and len(short) % r == 0)
    for pt in montgomery[1:]:
        u, v = pt
        point = ((u + shift) % p, v)
        if v == 0 or u == p - 1:
            exceptions.append(pt)
            order = next(k for k in range(1, len(short) + 1)
                         if multiple(p, wa, k, point) is None)
            orders.append(order)
            continue
        x, y = u * pow(v, -1, p) % p, (u - 1) * pow(u + 1, -1, p) % p
        assert (3 * x * x + y * y - 1 + x * x * y * y) % p == 0
        assert (multiple(p, wa, r, point) is None) == (x == 0 and y in (1, p - 1))
        inverse_u = (1 + y) * pow(1 - y, -1, p) % p
        inverse_v = inverse_u * pow(x, -1, p) % p
        assert (inverse_u, inverse_v) == pt
    print("092", (wa, wb), len(short), r, list(zip(exceptions, orders)))

    d = next(i for i in range(1, p) if pow(i, (p - 1) // 2, p) == p - 1)
    twist = (a * d * d % p, b * d ** 3 % p)
    twist_order = len(points(p, *twist))
    assert len(curve) + twist_order == 2 * p + 2
    print("093", d, twist, len(curve), twist_order)

    catalog = {(aa, bb): len(points(p, aa, bb)) for aa, bb in product(range(p), repeat=2)
               if (4 * aa ** 3 + 27 * bb * bb) % p}
    adjacent = {n: next(model for model in catalog if catalog[model] == n)
                for n in (p - 1, p, p + 1)}
    print("094", adjacent)

    candidates = list(product(range(5), repeat=2))
    infinity = [(x, y, 0) for x, y in candidates if x ** 3 % 5 == 0 and (x or y)]
    assert len(infinity) == 4
    print("095", infinity, len(candidates) - len(infinity))

    outcomes = Counter(assurance(*facts) for facts in product((True, False, None), repeat=3))
    assert assurance(True, None, True) == "unknown"
    print("096", dict(outcomes))

    aa, bb = adjacent[18]
    has_three = any(
        (3*x**4 + 6*aa*x*x + 12*bb*x - aa*aa) % p == 0
        and (x**3 + aa*x + bb) % p != 0
        and pow((x**3 + aa*x + bb) % p, (p-1)//2, p) == 1
        for x in range(p)
    )
    assert has_three
    print("097", (aa, bb), catalog[aa, bb], has_three, [20 % 3, 24 % 3])

    u = 3
    scaled = (a * u ** 4 % p, b * u ** 6 % p)
    j = j_invariant(p, a, b)
    assert len(curve) == len(points(p, *scaled)) and j == j_invariant(p, *scaled)
    print("098", (a, b), scaled, len(curve), j, first[1], first[1] * u ** 3 % p)

    rare = sum(n == p for n in catalog.values())
    print("099", rare, len(catalog), [round(x, 5) for x in rare_flag_coverage(20, rare / len(catalog))])

    triplet = next(pt for pt in points(p, aa, bb)[1:] if multiple(p, aa, 3, pt) is None)
    anomalous_model = adjacent[p]
    print("100", (aa, bb, triplet), applicable(p, aa, bb, 3, triplet),
          applicable(p, aa, bb, 3, None), applicable(p, a, b, 19, first),
          applicable(p, *anomalous_model, p, points(p, *anomalous_model)[1]))


if __name__ == "__main__":
    censoring()
    finite_size()
    finite_field_checks()
