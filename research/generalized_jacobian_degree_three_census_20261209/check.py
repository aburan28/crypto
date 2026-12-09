"""Check degree-three affine divisor counts for two fixed F5 and two S59 curves."""

from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement

from sage.all import EllipticCurve, GF, PolynomialRing


LABELS = ("distinct", "double_and_single", "triple", "one_plus_two", "degree_three")


def quotient(numerator, denominator):
    value, remainder = divmod(numerator, denominator)
    assert remainder == 0
    return value


def partition_counts(q, order, h2, h3, identity=False):
    """h2 and h3 count rational preimages of the fixed class under [2] and [3]."""
    trace = q + 1 - order
    order2 = q**2 + 1 - (trace**2 - 2*q)
    order3 = q**3 + 1 - (trace**3 - 3*q*trace)

    split = quotient(order**2 - 3*h2 + 2*h3, 6)
    repeated = order - 1 - h2 + int(identity)
    triple = h3 - int(identity)
    all_quadratics = quotient(order2 - order, 2)
    quadratics_with_given_trace = quotient(quotient(order2, order) - h2, 2)
    mixed = all_quadratics - quadratics_with_given_trace
    cubics = quotient(quotient(order3, order) - h3, 3)

    counts = (split - repeated, repeated - triple, triple, mixed, cubics)
    assert min(counts) >= 0 and sum(counts) == q**2
    return counts


def closed_point_traces(curve, degree):
    """Enumerate affine Frobenius orbits of the given length on a fixed F5 curve."""
    field = curve.base_field()
    q = int(field.order())
    extension = GF(q**degree, name=f"z{degree}")
    extended = curve.change_ring(extension)
    unseen = set(extended.points()) - {extended(0)}
    traces = []
    while unseen:
        start = next(iter(unseen))
        point = start
        orbit = []
        while point in unseen:
            unseen.remove(point)
            orbit.append(point)
            point = extended(point[0]**q, point[1]**q)
        assert point == start
        if len(orbit) == degree:
            trace = sum(orbit, extended(0))
            rational = curve(0) if trace.is_zero() else curve(field(trace[0]), field(trace[1]))
            traces.append(rational)
    return traces


def check_small_curve(a, b):
    q = 5
    curve = EllipticCurve(GF(q), [a, b])
    points = list(curve.points())
    affine = [point for point in points if not point.is_zero()]
    counts = {point: Counter() for point in points}
    rational_type = {3: "distinct", 2: "double_and_single", 1: "triple"}
    for divisor in combinations_with_replacement(affine, 3):
        kind = rational_type[len(set(divisor))]
        counts[sum(divisor, curve(0))][kind] += 1
    for trace in closed_point_traces(curve, 2):
        for point in affine:
            counts[point + trace]["one_plus_two"] += 1
    for trace in closed_point_traces(curve, 3):
        counts[trace]["degree_three"] += 1

    totals = Counter()
    for point in points:
        observed = tuple(counts[point][key] for key in LABELS)
        h2 = sum(2*x == point for x in points)
        h3 = sum(3*x == point for x in points)
        expected = partition_counts(q, len(points), h2, h3, point.is_zero())
        assert observed == expected, (point, observed, expected)
        totals.update(counts[point])
    print(f"F5 (a,b)=({a},{b})  classes={len(points)}  counts={tuple(totals[k] for k in LABELS)}")


def check_s59():
    q = 288230445959117953
    field = GF(q)
    x = PolynomialRing(field, "x").gen()
    for name, a, b in (("Rosetta", -3, 11), ("Archived F4", 112459185902291534, 225627685978838802)):
        curve = EllipticCurve(field, [a, b])
        order = int(curve.cardinality(algorithm="pari"))
        assert order % 3 == 1
        # On an odd-order class, the fiber of doubling is a translate of rational two-torsion.
        h2 = 1 + len((x**3 + a*x + b).roots(multiplicities=False))
        counts = partition_counts(q, order, h2, 1)
        split = sum(counts[:3])
        print(f"{name}  N={order}  h2={h2}  h3=1  counts={counts}")
        print(f"  Pr(1-smooth)={Fraction(split, q*q)}  Pr(2-smooth)={Fraction(split + counts[3], q*q)}")


if __name__ == "__main__":
    print("Columns:", ", ".join(LABELS))
    check_small_curve(2, 1)
    check_small_curve(0, 1)
    check_s59()
