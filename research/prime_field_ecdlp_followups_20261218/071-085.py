"""Exact small-field checks for leads 071–085. Run directly with Python 3."""
from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
from math import gcd
from random import Random


def rank(rows, modulus):
    matrix = [[value % modulus for value in row] for row in rows]
    if not matrix:
        return 0
    pivots = 0
    for col in range(len(matrix[0])):
        pivot = next((i for i in range(pivots, len(matrix)) if matrix[i][col]), None)
        if pivot is None:
            continue
        matrix[pivots], matrix[pivot] = matrix[pivot], matrix[pivots]
        reference = matrix[pivots]
        inverse = pow(reference[col], -1, modulus)
        for i in range(pivots + 1, len(matrix)):
            multiplier = matrix[i][col] * inverse % modulus
            matrix[i] = [(x - multiplier * y) % modulus for x, y in zip(matrix[i], reference)]
        pivots += 1
    return pivots


def affine_points(curve):
    p, a, b = curve
    return [None] + [(x, y) for x, y in product(range(p), repeat=2)
                     if (y*y - x*x*x - a*x - b) % p == 0]


def character_points(curve):
    p, a, b = curve
    squares = {y*y % p: y for y in range((p + 1)//2)}
    points = [None]
    for x in range(p):
        rhs = (x*x*x + a*x + b) % p
        if rhs in squares:
            y = squares[rhs]
            points.append((x, y))
            if y:
                points.append((x, p-y))
    return points


def add(curve, point, other):
    p, a, _ = curve
    if point is None:
        return other
    if other is None:
        return point
    x, y = point
    u, v = other
    if x == u and (y + v) % p == 0:
        return None
    if x == u:
        slope = (3*x*x+a) * pow(2*y, -1, p) % p
    else:
        slope = (v-y) * pow(u-x, -1, p) % p
    out_x = (slope*slope-x-u) % p
    return out_x, (slope * (x-out_x)-y) % p


def line_intersection_add(curve, point, other):
    p, a, b = curve
    if point is None:
        return other
    if other is None:
        return point
    x, y = point
    u, v = other
    if x == u:
        if y != v or y == 0:
            return None
        slope = next(m for m in range(p) if (2*y*m - 3*x*x - a) % p == 0)
    else:
        slope = next(m for m in range(p) if (y + m*(u-x) - v) % p == 0)
    intercept = (y-slope*x) % p
    roots = []
    for z in range(p):
        if (z**3 + a*z + b - (slope*z+intercept)**2) % p:
            continue
        roots.append(z)
        if (3*z*z + a - 2*slope*(slope*z+intercept)) % p == 0:
            roots.append(z)
            if (6*z - 2*slope*slope) % p == 0:
                roots.append(z)
    roots.remove(x)
    roots.remove(u)
    assert len(roots) == 1
    z = roots[0]
    return z, (-slope*z-intercept) % p


def mul(curve, point, n):
    acc = None
    while n:
        if n % 2:
            acc = add(curve, acc, point)
        point = add(curve, point, point)
        n //= 2
    return acc


def relation_witnesses(curve, base):
    labels = {point: i for i, point in enumerate(base)}
    witnesses = []
    for i, j in product(range(len(base)), repeat=2):
        k = labels.get(add(curve, base[i], base[j]))
        if k is None:
            continue
        row = [0] * len(base)
        row[i] += 1
        row[j] += 1
        row[k] -= 1
        witnesses.append((i, j, k, tuple(row)))
    return witnesses


def support(row):
    return tuple(i for i, value in enumerate(row) if value)


def components(rows, width):
    labels = list(range(width))
    for row in rows:
        edge = support(row)
        if edge:
            merge = {labels[index] for index in edge}
            labels = [min(merge) if label in merge else label for label in labels]
    return len(set(labels))


def shuffle_support(rows, rng, number_of_swaps):
    edges = [dict(enumerate(row)) for row in rows]
    for _ in range(number_of_swaps):
        i, j = rng.sample(range(len(rows)), 2)
        left = [k for k in edges[i] if edges[i][k] and not edges[j][k]]
        right = [k for k in edges[j] if edges[j][k] and not edges[i][k]]
        if left and right:
            a, b = rng.choice(left), rng.choice(right)
            edges[j][a], edges[i][b] = edges[j][b], edges[i][a]
            edges[i][a] = edges[j][b] = 0
    return [tuple(edge.values()) for edge in edges]


def short_inconsistency(rows, responses, modulus):
    for size in range(1, len(rows)+1):
        for subset in combinations(range(len(rows)), size):
            original = [rows[i] for i in subset]
            augmented = [rows[i] + (responses[i],) for i in subset]
            if rank(augmented, modulus) > rank(original, modulus):
                return size, tuple(i+1 for i in subset)
    return None


def distinct_triples(curve, base):
    return sum(i != j and i != k and j != k
               for i, j, k, _ in relation_witnesses(curve, base))


def nonsingular_models(p):
    return [(p, a, b) for a, b in product(range(p), repeat=2)
            if (4*a**3+27*b*b) % p]


def canonical_scale(curve):
    p, a, b = curve
    return min((p, a*u**4 % p, b*u**6 % p) for u in range(1, p))


def fingerprint(curve):
    p, a, b = curve
    if a == 0:
        return ("j0", pow(b, (p-1)//gcd(6, p-1), p))
    if b == 0:
        return ("j1728", pow(a, (p-1)//gcd(4, p-1), p))
    j = 1728*4*a**3 * pow(4*a**3+27*b*b, -1, p) % p
    return ("other-j", j, pow(b*pow(a, -1, p) % p, (p-1)//2, p))


def torsion_counts(curve):
    p, a, b = curve
    count_two = 1 + sum((x**3+a*x+b) % p == 0 for x in range(p))
    count_three = 1 + sum(
        (3*x**4+6*a*x*x+12*b*x-a*a) % p == 0
        for x, _ in character_points(curve)[1:]
    )
    return count_two, count_three


def primes_in(n):
    assert n >= 1
    return [p for p in range(2, n+1) if n % p == 0
            and all(p % k for k in range(2, p))]


def order_certificate(curve, point, n, factors):
    if point not in affine_points(curve) or n < 1:
        return False
    if factors != primes_in(n) or mul(curve, point, n) is not None:
        return False
    return all(mul(curve, point, n//ell) is not None for ell in factors)


def rank_trajectories(rows, weights, modulus):
    means = []
    for length in range(1, 5):
        expectation = Fraction()
        for indices in product(range(len(rows)), repeat=length):
            probability = Fraction(1)
            for i in indices:
                probability *= weights[i]
            expectation += probability * rank([rows[i] for i in indices], modulus)
        means.append(str(expectation))
    return means


def interval_coverage(rows, modulus, rng, draws=150, resamples=100):
    population_nullity = len(rows[0]) - rank(rows, modulus)
    covers = 0
    for _ in range(draws):
        sample = rng.choices(rows, k=7)
        values = sorted(len(rows[0]) - rank(rng.choices(sample, k=7), modulus)
                        for _ in range(resamples))
        covers += values[2] <= population_nullity <= values[97]
    return population_nullity, covers, draws


def main():
    toy = (17, 2, 2)
    generator = (5, 1)
    r = len(affine_points(toy))
    assert r == 19 and mul(toy, generator, r) is None
    base = [mul(toy, generator, k) for k in range(1, 7)]
    witnesses = relation_witnesses(toy, base)
    counts = Counter(witness[-1] for witness in witnesses)
    rows = list(counts)
    support_to_rows = defaultdict(list)
    for row in rows:
        support_to_rows[support(row)].append(row)
    witness_weights = [Fraction(counts[row], len(witnesses)) for row in rows]
    support_weights = [Fraction(1, len(support_to_rows)*len(support_to_rows[support(row)]))
                       for row in rows]
    full_rank = rank(rows, r)
    print("072", len(witnesses), len(rows), len(support_to_rows), full_rank,
          rank_trajectories(rows, witness_weights, r),
          rank_trajectories(rows, support_weights, r))
    synthetic = [(2, 4, 0), (0, 6, 0), (2, 10, 0)]
    print("073", {p: rank(synthetic, p) for p in (2, 3, 5, 7, 19)})

    rng = Random(74085)
    reference_degrees = Counter(i for row in rows for i in support(row))
    null = Counter()
    for _ in range(200):
        shuffled = shuffle_support(rows, rng, 60)
        assert Counter(i for row in shuffled for i in support(row)) == reference_degrees
        assert [Counter(row) for row in shuffled] == [Counter(row) for row in rows]
        null[(components(shuffled, len(base)), len(base)-rank(shuffled, r))] += 1
    print("074", reference_degrees, (components(rows, len(base)), len(base)-full_rank),
          sorted(null.items()))
    normalization = (1,)+(0,)*(len(base)-1)
    control = rows + [normalization]
    responses = [0]*len(rows)+[1]
    lengths = []
    for i in range(len(control)):
        tampered = responses.copy()
        tampered[i] += 1
        witness = short_inconsistency(control, tampered, r)
        lengths.append((len(support(control[i])), witness))
    print("075", lengths)
    cert_rows = [control[i-1] for i in (1, 2, 3, 6)]
    coefficients = next((1, *tail) for tail in product(range(r), repeat=3)
                        if all(sum(c*x for c, x in zip((1, *tail), column)) % r == 0
                               for column in zip(*cert_rows)))
    print("075 certificate for first row error", coefficients)

    by_output = defaultdict(list)
    for i, j, k, _ in witnesses:
        if i <= j:
            by_output[k+1].append((i+1, j+1))
    print("076", by_output[3], by_output[5])
    short = [row for row in rows if max(support(row)) < 4] + [normalization]
    print("077", interval_coverage(short, r, Random(77)),
          interval_coverage(control, r, Random(177)))

    weight_histogram = Counter(counts.values())
    support_totals = Counter(support(row) for _, _, _, row in witnesses)
    print("080", sorted(weight_histogram.items()), sorted(Counter(support_totals.values()).items()),
          sum(witness_weights[i] / (len(rows)*witness_weights[i]) for i in range(len(rows))))

    train, holdout = [], []
    verified_pairs = 0
    for p in (5, 7, 11, 13, 17, 19):
        models = nonsingular_models(p)
        by_scale = defaultdict(set)
        by_invariant = defaultdict(set)
        for curve in models:
            by_scale[canonical_scale(curve)].add(curve)
            by_invariant[fingerprint(curve)].add(curve)
        assert {frozenset(x) for x in by_scale.values()} == {frozenset(x) for x in by_invariant.values()}
        entries = []
        for curve in sorted(by_scale):
            affine = affine_points(curve)
            independently_counted = character_points(curve)
            assert len(affine) == len(independently_counted)
            assert set(affine) == set(independently_counted)
            t2, t3 = torsion_counts(curve)
            assert t2 == sum(mul(curve, point, 2) is None for point in affine)
            assert t3 == sum(mul(curve, point, 3) is None for point in affine)
            trace = p+1-len(affine)
            automorphisms = (p-1)//len(by_scale[curve])
            if curve[1] == 0 or curve[2] == 0:
                entries.append(automorphisms)
            largest = max(primes_in(len(affine)), default=1)
            if largest >= 7:
                subgroup = [point for point in affine[1:] if mul(curve, point, largest) is None]
                assert len(subgroup) == largest-1
                sample = sorted(subgroup)[:5]
                if p <= 13:
                    train.append((curve, trace, largest, distinct_triples(curve, sample)))
                else:
                    holdout.append((curve, trace, largest, sample))
            if p in (5, 7):
                for point, other in product(affine, repeat=2):
                    assert add(curve, point, other) == line_intersection_add(curve, point, other)
                    verified_pairs += 1
        print("083", p, len(models), len(by_scale), sorted(Counter(entries).items()))

    matched_orders = sorted({x[2] for x in train} & {x[2] for x in holdout})
    train_matched = [x for x in train if x[2] in matched_orders]
    scale = Fraction(sum(x[3] for x in train_matched)) / sum(
        (Fraction(60, x[2]-2) for x in train_matched), Fraction())
    residuals = defaultdict(list)
    predictions = [(curve, trace, order, sample, scale*Fraction(60, order-2))
                   for curve, trace, order, sample in holdout if order in matched_orders]
    for curve, trace, order, sample, prediction in predictions:
        residuals[(curve[0], trace, order)].append(distinct_triples(curve, sample) - prediction)
    print("078", matched_orders, len(train_matched), len(predictions), scale,
          [(key, len(values), str(sum(values)/len(values))) for key, values in sorted(residuals.items())])
    for p in (17, 19):
        values = [value for key, group in residuals.items() if key[0] == p for value in group]
        print("078 mean error", p, str(sum(values)/len(values)))

    catalog = defaultdict(list)
    for p in (5, 7, 11, 13, 17, 19):
        for curve in sorted({canonical_scale(c) for c in nonsingular_models(p)}):
            n = len(affine_points(curve))
            largest = max(primes_in(n), default=1)
            if largest >= 5:
                _, a, b = curve
                autos = sum(a*u**4 % p == a and b*u**6 % p == b for u in range(1, p))
                catalog[(p, p+1-n, n//largest)].append((curve[1:], autos))
    paired = next((key, entries) for key, entries in sorted(catalog.items())
                  if len({autos for _, autos in entries}) > 1)
    print("081", paired)
    print("082", [order_certificate(toy, point, n, factors)
                  for point, n, factors in ((generator, 19, [19]), (generator, 38, [2, 19]),
                                              (generator, 17, [17]), (None, 19, [19]),
                                              (None, 1, []), (generator, 38, [19]),
                                              ((0, 0), 19, [19]))])

    def sample(points):
        cutoff = 256 - (256 % len(points))
        stream = (sha256(f"prime-field-catalog-084:{i}".encode()).digest()[0] for i in range(500))
        return [points[byte % len(points)] for byte in stream if byte < cutoff][:128]

    affine = affine_points(toy)
    alternate = [None] + sorted(character_points(toy)[1:])
    assert sample(affine) == sample(alternate)
    sampled = sample(affine)
    encoded = b"".join(bytes((0,)) if point is None else bytes((1, *point))
                       for point in sampled)
    print("084", sampled[:8], sorted(Counter(sampled).values()), sha256(encoded).hexdigest())

    doubled = add(toy, generator, generator)
    inverse = (generator[0], -generator[1] % toy[0])
    assert doubled == line_intersection_add(toy, generator, generator)
    assert add(toy, generator, inverse) is None
    summed = add(toy, generator, doubled)
    assert summed == line_intersection_add(toy, generator, doubled)
    x, y = summed
    assert (x, y+1) not in affine
    homogeneous = (2*x % toy[0], 2*y % toy[0], 2)
    assert (homogeneous[0] * pow(homogeneous[2], -1, toy[0]) % toy[0],
            homogeneous[1] * pow(homogeneous[2], -1, toy[0]) % toy[0]) == summed
    print("085", verified_pairs, "independent additions agreed", doubled, summed, homogeneous)


if __name__ == "__main__":
    main()
