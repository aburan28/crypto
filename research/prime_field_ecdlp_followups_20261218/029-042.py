"""Replay the exact small-field checks for prime-field ECDLP leads 029–042."""

from collections import Counter, defaultdict
from cmath import exp, pi
from itertools import product
from math import isclose, log2
from pathlib import Path
from statistics import mean
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from tools.sitegen.worked.arith import CurveFp2, Fp2, ec_add, ec_mul, ec_neg, ec_points


def points(a, b, p):
    return [None, *ec_points(a, b, p)]


def shift(point, r, p):
    return None if point is None else ((point[0] + r) % p, point[1])


def scale(point, u, p):
    return None if point is None else (point[0] * u**2 % p, point[1] * u**3 % p)


def quotient(point, a, b, p):
    """Degree-two quotient in coordinates y² = x³ + a*x² + b*x."""
    if point is None or point == (0, 0):
        return None
    x, y = point
    inv_x = pow(x, -1, p)
    return ((x + a + b * inv_x) % p, y * (1 - b * inv_x**2) % p)


def targets(a, b, p):
    return -2 * a % p, (a * a - 4 * b) % p


def short_coefficients(a, b, p):
    a_over_3 = a * pow(3, -1, p) % p
    return ((b - a * a_over_3) % p, (2 * a_over_3**3 - a_over_3 * b) % p)


def gauss_i(point, i, p):
    return None if point is None else ((-point[0]) % p, i * point[1] % p)


def ord_prime_subgroup(a, p, r, group):
    generator = next(P for P in group if P is not None and ec_mul(r, P, a, p) is None)
    return [ec_mul(k, generator, a, p) for k in range(r)]


def model_reduction(group):
    p, a = 17, -1
    coefficients = a * 2**4 % p, 0
    scaled = {scale(P, 2, p) for P in group}
    assert scaled == set(points(*coefficients, p))
    assert all(
        scale(ec_add(P, Q, a, p), 2, p)
        == ec_add(scale(P, 2, p), scale(Q, 2, p), coefficients[0], p)
        for P, Q in product(group, repeat=2)
    )
    collapsed = {scale(P, p, p) for P in group}
    assert collapsed == {None, (0, 0)}
    print("029", len(group), len(scaled), len(collapsed), len(points(0, 0, p)))


def tangent_directions():
    # Base points with x=0,4 on y² = x³ + x + 1.
    p = 17
    x1, y1, x2, y2 = 0, 1, 4, 16
    inv_gap = pow(x2 - x1, -1, p)
    m = (y2 - y1) * inv_gap % p
    c = y1
    x3 = (m * m - x1 - x2) % p
    assert (y2 * y2 - (x2**3 + x2 + 1)) % p == 0
    outputs = []
    for da, db in ((1, 0), (0, 1), (4, 6)):
        dy1 = db * pow(2 * y1, -1, p) % p
        dy2 = (da * x2 + db) * pow(2 * y2, -1, p) % p
        dm, dc = (dy2 - dy1) * inv_gap % p, dy1
        dx3 = 2 * m * dm % p
        # Derivatives of the t², t, and constant coefficients of
        # t³ + at + b - (mt+c)² = (t-x1)(t-x2)(t-x3).
        left = [(-2 * m * dm) % p, (da - 2 * (dm * c + m * dc)) % p, (db - 2 * c * dc) % p]
        right = [(-dx3) % p, ((x1 + x2) * dx3) % p, (-x1 * x2 * dx3) % p]
        assert left == right
        denominator = 4 + 27
        dj = 1728 * (12 * da * denominator - 4 * (12 * da + 54 * db))
        dj = dj * pow(denominator**2, -1, p) % p
        outputs.append((da, db, dx3, dj))
    print("030", x3, outputs)


def subgroup_transfer():
    p, a, r = 19, 1, 5
    H = ord_prime_subgroup(a, p, r, points(a, 0, p))
    images = [quotient(P, 0, a, p) for P in H]
    assert images == [ec_mul(k, images[1], -4 * a, p) for k in range(r)]
    assert len(set(images)) == r
    assert quotient((0, 0), 0, a, p) is None
    print("031", H[1], images[1], images)


def dual_and_cycle(group):
    p, a, i = 17, -1, 4
    assert (i * i + 1) % p == 0
    u = 1 + i
    assert u**4 % p == -4 % p
    for P in group:
        D = scale(quotient(quotient(P, 0, a, p), 0, -4 * a, p), pow(2, -1, p), p)
        expected = ec_mul(2, P, a, p)
        assert D == expected and ec_neg(D, p) == expected
        assert scale(quotient(P, 0, a, p), pow(u, -1, p), p) == ec_add(P, gauss_i(P, i, p), a, p)
    normalized = {
        tuple(scale(quotient(P, 0, a, p), pow(u * unit, -1, p), p) for P in group)
        for unit in (1, -1, i, -i)
    }
    assert len(normalized) == 4
    assert len({ec_mul(2, P, a, p) for P in group}) == 4
    P = next(P for P in group if ec_mul(2, P, a, p) == (1, 0))
    D = ec_mul(2, P, a, p)
    assert gauss_i(D, i, p) == (16, 0)
    print("032", len(group), len({ec_mul(4, P, a, p) for P in group}))
    print("033", P, D, gauss_i(D, i, p))
    # Conjugate degree-five endomorphisms agree up to sign on this entire
    # rational group because their sum is multiplication by four.
    for P in group:
        twice = ec_mul(2, P, a, p)
        imaginary = gauss_i(P, i, p)
        alpha = ec_add(twice, imaginary, a, p)
        conjugate = ec_add(twice, ec_neg(imaginary, p), a, p)
        assert conjugate == ec_neg(alpha, p)
        assert ec_mul(5, P, a, p) == ec_add(
            ec_mul(2, alpha, a, p), ec_neg(gauss_i(alpha, i, p), p), a, p
        )
    print("034", len(normalized), u, len({quotient(P, 0, a, p) for P in group}))


def extension_descent():
    p, a = 11, 1
    F = Fp2(p, nonresidue=-1)
    E = CurveFp2(F, (a, 0), (0, 0))
    target = CurveFp2(F, ((-4 * a) % p, 0), (0, 0))
    zero = (0, 0)
    i = (0, 1)

    def frost(P):
        return None if P is None else tuple((u, -v % p) for u, v in P)

    def automorphism(P):
        return None if P is None else (F.neg(P[0]), F.mul(i, P[1]))

    def map_over_extension(P):
        if P is None or P[0] == zero:
            return None
        x, y = P
        inv_x = F.inv(x)
        return (F.add(x, F.scale(a, inv_x)),
                F.mul(y, F.sub((1, 0), F.scale(a, F.mul(inv_x, inv_x)))))

    ext = {None}
    for x in product(range(p), repeat=2):
        y = F.sqrt(E.rhs(x))
        if y is not None:
            ext.update(((x, y), (x, F.neg(y))))
    assert len(ext) == E.point_count()
    rational = [P for P in ext if frost(P) == P]
    assert len(rational) == len(points(a, 0, p))

    count_phi = count_mixed = count_auto = count_mixed_rational = 0
    witness = None
    for P in ext:
        T = map_over_extension(P)
        M = automorphism(T)
        pi_P = frost(P)
        assert target.contains(T) and target.contains(M)
        assert frost(T) == map_over_extension(pi_P)
        assert frost(M) == target.neg(automorphism(map_over_extension(pi_P)))
        phi_fixed = frost(T) == T
        mixed_fixed = frost(M) == M
        assert phi_fixed == (map_over_extension(E.add(pi_P, E.neg(P))) is None)
        assert mixed_fixed == (map_over_extension(E.add(pi_P, P)) is None)
        count_phi += phi_fixed
        count_mixed += mixed_fixed
        if P in rational:
            count_auto += frost(automorphism(P)) == automorphism(P)
            count_mixed_rational += mixed_fixed
            if not mixed_fixed:
                witness = (P, M)
    P = ((5, 0), (3, 0))
    assert E.contains(P) and frost(automorphism(P)) != automorphism(P)
    mixed_witness = automorphism(map_over_extension(P))
    assert mixed_witness == ((8, 0), (0, 2)) and witness is not None
    print("035", len(rational), count_mixed_rational, P, mixed_witness)
    print("036", len(rational), count_auto, P, automorphism(P))
    print("040", len(ext), count_phi, count_mixed, count_mixed_rational)


def conductor_normalization(group):
    p, a, b = 17, -1, 0
    print("037")
    for r in (0, 1, 16):
        aq, bq = targets(3 * r, 3 * r * r + a, p)
        sa, sb = short_coefficients(aq, bq, p)
        source_points = [shift(P, -r, p) for P in group]
        image = [shift(quotient(P, 3 * r, 3 * r * r + a, p), aq * pow(3, -1, p), p)
                 for P in source_points]
        assert set(image) <= set(points(sa, sb, p))
        print("  down" if r else "  horizontal", r, (sa, sb), window(p, image))
        if r == 1:
            # The dual is applied to the unshifted generalized quotient model
            # and divided by the scale 2 to return to the original shift chart.
            quotient_group = [
                shift(P, -aq * pow(3, -1, p), p) for P in points(sa, sb, p)
            ]
            ascending = [
                shift(scale(quotient(P, aq, bq, p), pow(2, -1, p), p), r, p)
                for P in quotient_group
            ]
            assert set(ascending) <= set(points(a, b, p))
            print("  up", r, (a % p, b), window(p, ascending))


def window(p, group):
    counts = [sum(P is not None and 0 <= P[0] <= 4 for P in (scale(Q, u, p) for Q in group))
              for u in range(1, p)]
    return (counts[0], min(counts), max(counts), mean(counts), len(group))


def kernel_conditioning(group):
    p = 17
    kernel = {None, (0, 0)}
    hit = {P for P in group if P is not None and P[0] <= 4}
    observed = len(hit - kernel)
    assert (len(hit), observed) == (4, 3)
    images = [quotient(P, 0, -1, p) for P in group if P not in kernel]
    counts = Counter(images)
    assert len(counts) == 7 and set(counts.values()) == {2}
    target = ec_points(4, 0, p)
    hit_image = sum(P[0] <= 4 for P in images)
    hit_target = sum(P[0] <= 4 for P in target)
    assert (hit_image, hit_target) == (6, 3)
    print("038", len(hit), len(group), observed, len(images), len(counts),
          hit_image, hit_target, len(target))


def degree_and_image(group):
    p = 7
    small = points(1, 0, p)
    subgroup = ord_prime_subgroup(1, 19, 5, points(1, 0, 19))
    cases = {
        "doubling over F17": (4, 4, group, lambda P: ec_mul(2, P, -1, 17)),
        "doubling over F7": (4, 4, small, lambda P: ec_mul(2, P, 1, p)),
        "Frobenius over F17": (17, 1, group, lambda P: None if P is None else tuple(x**17 % 17 for x in P)),
        "two-isogeny over F17": (2, 2, group, lambda P: quotient(P, 0, -1, 17)),
        "two-isogeny on order-five subgroup": (2, 2, subgroup, lambda P: quotient(P, 0, 1, 19)),
    }
    for label, (degree, separable, domain, mapping) in cases.items():
        counts = Counter(map(mapping, domain))
        assert len(domain) == len(counts) * counts[None]
        assert set(counts.values()) == {counts[None]} and counts[None] <= separable
        print("039", label, (degree, separable, len(domain), counts[None], len(counts)))


def entropy(counts):
    return log2(sum(counts)) - sum(v * log2(v) for v in counts) / sum(counts)


def coordinate_entropy(group):
    p = 17
    for coordinate in (0, 1):
        counts = Counter(None if P is None else P[coordinate] for P in group)
        print("041", "xy"[coordinate], dict(sorted(Counter(counts.values()).items())),
              f"{entropy(list(counts.values())):.6f}")
    branch = sum(P is not None and P[1] == 0 for P in group) + 1
    full = [1] * branch + [2] * (p + 1 - branch)
    print("041 full", f"{entropy(full):.6f}")


def fourier_by_trace():
    p, r = 41, 7
    roots = [exp(2j * pi * j / p) for j in range(p)]
    bins = defaultdict(list)
    for a, b in product(range(p), repeat=2):
        if (4 * a**3 + 27 * b**2) % p == 0:
            continue
        group = points(a, b, p)
        if len(group) % r:
            continue
        H = ord_prime_subgroup(a, p, r, group)
        xs = {P[0] for P in H if P is not None}
        assert len(xs) == 3
        spectrum = [abs(sum(roots[k * x % p] for x in xs) / len(xs))**2 for k in range(p)]
        assert isclose(sum(spectrum[1:]), p / 3 - 1)
        scaled_H = {scale(P, 2, p) for P in H}
        new_a, new_b = (2**4 * a) % p, (2**6 * b) % p
        scaled_group = points(new_a, new_b, p)
        assert len(scaled_group) == len(group) and scaled_H <= set(scaled_group)
        scaled_xs = {P[0] for P in scaled_H if P is not None}
        assert all(
            isclose(spectrum[4 * k % p], abs(sum(roots[k * x % p] for x in scaled_xs) / 3)**2,
                    abs_tol=1e-15)
            for k in range(1, p)
        )
        bins[p + 1 - len(group)].append((spectrum[1], max(spectrum[1:]), spectrum[4]))
    for t, data in sorted(bins.items()):
        peaks = [peak for _, peak, _ in data]
        changed = sum(not isclose(first, fourth, abs_tol=1e-12) for first, _, fourth in data)
        print("042", t, len(data), f"{min(peaks):.6f}", f"{mean(peaks):.6f}",
              f"{max(peaks):.6f}", changed)


def main():
    group = points(-1, 0, 17)
    model_reduction(group)
    tangent_directions()
    subgroup_transfer()
    dual_and_cycle(group)
    extension_descent()
    conductor_normalization(group)
    kernel_conditioning(group)
    degree_and_image(group)
    coordinate_entropy(group)
    fourier_by_trace()


if __name__ == "__main__":
    main()
