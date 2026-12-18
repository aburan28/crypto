"""Replay the small-field and finite-transcript checks for leads 043–056."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import log2


def points(p, a=2, b=3):
    assert (4 * a**3 + 27 * b**2) % p
    return [None] + [
        (x, y)
        for x in range(p)
        for y in range(p)
        if (y * y - x**3 - a * x - b) % p == 0
    ]


def add(left, right, p, a=2):
    if left is None:
        return right
    if right is None:
        return left
    x, y = left
    u, v = right
    if x == u:
        if (y + v) % p == 0:
            return None
        slope = (3 * x * x + a) * pow(2 * y, -1, p) % p
    else:
        slope = (v - y) * pow(u - x, -1, p) % p
    out = (slope * slope - x - u) % p
    return (out, (slope * (x - out) - y) % p)


def xcoord(point):
    return None if point is None else point[0]


def chi(n, p):
    value = pow(n % p, (p - 1) // 2, p)
    return -1 if value == p - 1 else value


def cyclic_discrepancy(xs, p, width):
    multiplicities = Counter(xs)
    scaled = max(
        abs(p * sum(multiplicities[(start + i) % p] for i in range(width))
            - width * len(xs))
        for start in range(p)
    )
    return Fraction(scaled, p * len(xs))


def entropy(weights):
    return -sum(float(w) * log2(float(w)) for w in weights if w)


def main():
    p = 43
    curve = points(p)
    affine = curve[1:]
    fibers = Counter(xcoord(point) for point in curve)
    assert not fibers[0] and fibers[2] == 2

    cross = []
    for translation in curve:
        terms = [
            chi(point[0] * (other[0] - 2), p)
            for point in affine
            if (other := add(point, translation, p)) is not None
        ]
        cross.append(sum(terms))
    assert (min(cross), max(cross), cross[0]) == (-15, 14, 5)
    print("043", sorted(Counter(cross).items()))

    discrepancy = []
    for prime in (41, 43, 53, 59):
        xs = [x for x, _ in points(prime)[1:]]
        values = [
            cyclic_discrepancy([u * u * x % prime for x in xs], prime, 8)
            for u in range(1, prime)
        ]
        discrepancy.append((prime, len(xs), values[0], min(values), max(values)))
    for first, second in zip(discrepancy[::2], discrepancy[1::2]):
        assert first[0] % 4 == 1 and second[0] % 4 == 3
        assert first[2] < second[2] and first[4] > second[3]
    print("044", [(q, n, *(str(v) for v in row)) for q, n, *row in discrepancy])

    translation = (1, 7)
    position = None
    walk = set()
    for _ in curve:
        walk.add(position)
        position = add(position, translation, p)
    assert walk == set(curve) and position is None
    consecutive = Counter(
        (xcoord(point), xcoord(add(point, translation, p))) for point in curve
    )
    n = len(curve)
    variation = sum(
        Fraction(abs(n * consecutive[x, z] - fibers[x] * fibers[z]), 2 * n**2)
        for x, z in product(fibers, repeat=2)
    )
    assert len(consecutive) == 46 and variation == Fraction(485, 529)
    print("045", len(consecutive), variation)

    for prime in (41, 43, 53, 59):
        counts = Counter(x for x, _ in points(prime)[1:])
        singleton = sum(count == 1 for count in counts.values())
        pairs = sum(count == 2 for count in counts.values())
        m1, m2 = sum(counts.values()), sum(count**2 for count in counts.values())
        assert singleton == 2 * m1 - m2 and pairs == (m2 - m1) // 2
        observed = sum(count**4 for count in counts.values())
        null = singleton + 8 * (prime - singleton)
        assert observed == 7 * m2 - 6 * m1
        print("046", prime, singleton, pairs, f"{observed}/{prime}", f"{null}/{prime}")

    subset = [x for x, y in affine if chi(y, p) == 1]
    u, shift = 3, 5
    scale = u * u % p
    transformed = [
        (x + shift) % p
        for x, y in points(p, 2 * u**4, 3 * u**6)[1:]
        if chi(y, p) == chi(u, p)
    ]
    assert len(subset) == len(transformed) == 22
    for frequency in range(p):
        actual = Counter(frequency * x % p for x in transformed)
        original = Counter(frequency * scale * x % p for x in subset)
        predicted = Counter({(k + frequency * shift) % p: v for k, v in original.items()})
        assert actual == predicted
    print("047", len(subset), p)

    base = sum(chi(x - 1, p) for x, _ in affine)
    common = sum(chi(x - 1, p) for x, _ in affine if x == 2)
    reduced = sum(chi((x - 2)**2 * (x - 1), p) for x, _ in affine)
    assert base - reduced == common == 2
    print("048", base, common, reduced, len(affine) - fibers[2])

    positive_lifts = [(x, y) for x, y in affine if 0 < y < p - y]
    fixed = sum(chi(x, p) * chi(y, p) for x, y in positive_lifts)
    randomized = sum(
        chi(x, p) * (chi(y, p) + chi(-y, p))
        for x, y in positive_lifts
    )
    assert (len(positive_lifts), fixed, randomized) == (22, -2, 0)
    print("049", len(positive_lifts), fixed, randomized)

    tiny = points(7, 1, 4)
    subgroup = {add(point, point, 7, 1) for point in tiny}

    def score(sample):
        return sum(add(left, right, 7, 1) in sample for left, right in product(sample, repeat=2))

    def profile(sample):
        return tuple(sorted(Counter(map(xcoord, sample)).values()))

    fixed_identity = [
        {None, *other} for other in combinations(tiny[1:], len(subgroup) - 1)
    ]
    matched_profile = [sample for sample in fixed_identity if profile(sample) == profile(subgroup)]
    assert len(subgroup) == 5 and score(subgroup) == 25
    assert sum(score(sample) == 25 for sample in fixed_identity) == 1
    matched_scores = Counter(map(score, matched_profile))
    average = Fraction(sum(map(score, fixed_identity)), len(fixed_identity))
    assert matched_scores == {13: 3, 19: 2, 25: 1} and average == Fraction(955, 63)
    print("050", len(fixed_identity), len(matched_profile), sorted(matched_scores.items()), average)

    for bit_count in (0, 1, 2, 4):
        bucket_count = 2**bit_count
        advice = Counter(k % bucket_count for k in range(11))
        assert len(advice) == min(bucket_count, 11)
    rare = Counter(k == 3 for k in range(11))
    assert rare == {False: 10, True: 1}
    print("052", Fraction(rare[True], 11), Fraction(len(rare), 11))

    roots = [k for k in range(11) if (k - 2) * (k - 5) * (k - 7) % 11 == 0]
    assert roots == [2, 5, 7]
    assert all((k**11 - k) % 11 == 0 for k in range(11))
    print("053", roots)

    for left, right in product(curve, repeat=2):
        negative = None if right is None else (right[0], -right[1] % p)
        assert (xcoord(left) == xcoord(right)) == (left in (right, negative))
    y_fibers = Counter(y for _, y in affine)
    example = next(y for y, count in sorted(y_fibers.items()) if count > 1)
    print("054", [point for point in affine if point[1] == example])

    for a, b, c, d in product(range(11), repeat=4):
        if (a, b) in ((c, d), (-c % 11, -d % 11)):
            continue
        collisions = sum(
            (a * k + b - c * k - d) * (a * k + b + c * k + d) % 11 == 0
            for k in range(11)
        )
        assert collisions <= 2
    print("055", "checked every pair of affine forms over F_11")

    orders = (5, 7)
    prior = Counter()
    conditional_parity = []
    preprocess_success = Fraction(0)
    parity_success = Fraction(0)
    for r in orders:
        b = 10 if r == 5 else 1
        subgroup = {add(point, point, 11, 1) for point in points(11, 1, b)}
        assert len(subgroup) == r
        for generator in subgroup - {None}:
            seen = {None}
            value = None
            for _ in range(r - 1):
                value = add(value, generator, 11, 1)
                seen.add(value)
            assert len(seen) == r and add(value, generator, 11, 1) is None
            for k in range(r):
                prior[k] += Fraction(1, 2 * r * (r - 1))
        conditional_parity.append(entropy(Fraction(n, r) for n in Counter(k % 2 for k in range(r)).values()))
        preprocess_success += Fraction(1, 2 * r)
        parity_success += Fraction(1, r)
    assert sum(prior.values()) == 1
    info_order = entropy(prior.values()) - (log2(5) + log2(7)) / 2
    assert max(prior.values()) == preprocess_success == Fraction(6, 35)
    assert parity_success == Fraction(12, 35)
    print("056", f"I(K;R)={info_order:.9f}",
          f"I(K;parity|R,G)={sum(conditional_parity) / 2:.9f}",
          preprocess_success, parity_success)


if __name__ == "__main__":
    main()
