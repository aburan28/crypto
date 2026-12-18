"""Deterministic synthetic checks for leads 057, 058, and 061–070."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from tools.sitegen.worked.arith import ec_points
from tools.sitegen.worked.splitting import CurveFq, Fq, embedding_degree, miller


def report(lead, *values):
    print(f"{lead:03}", *values)


def variance(samples):
    mean = Fraction(sum(samples), len(samples))
    return sum((x - mean) ** 2 for x in samples) / len(samples)


def sampling():
    shared = Fraction(sum(x < b and y < b for b, x, y in product((1, 3), range(5), range(5))), 50)
    fresh = Fraction(sum(x < b and y < c for b, c, x, y in product((1, 3), (1, 3), range(5), range(5))), 100)
    assert shared == Fraction(1, 5) and fresh == Fraction(4, 25)
    report(57, shared, fresh)

    fixed_step = [sum((x + j) % 11 < 3 for j in range(3)) for x in range(11)]
    random_step = [sum((x + j * d) % 11 < 3 for j in range(3)) for x, d in product(range(11), range(1, 11))]
    variances = variance(fixed_step) / 9, Fraction(8, 121), variance(random_step) / 9
    assert variances == (Fraction(128, 1089), Fraction(8, 121), Fraction(32, 605))
    report(58, *variances)


def points(E):
    F = E.F
    elems = tuple(product(range(F.p), repeat=F.k))
    roots = defaultdict(list)
    for y in elems:
        roots[F.mul(y, y)].append(y)
    return [None] + [(x, y) for x in elems for y in roots[E.rhs(x)]]


def neg(E, P):
    return None if P is None else (P[0], E.F.neg(P[1]))


def distortion(E, P, i):
    return None if P is None else (E.F.neg(P[0]), E.F.mul(i, P[1]))


def frobenius(E, P):
    return None if P is None else tuple(E.F.pow(c, E.F.p) for c in P)


def normalized(E, P, R, r):
    """Evaluate f with divisor r(P) - r(O) for the r=2 or r=3 fixtures."""
    F = E.F
    x, y = P
    s, t = R
    if r == 2:
        return F.sub(s, x)
    assert r == 3
    slope = F.mul(F.add(F.scale(3, F.mul(x, x)), E.a), F.inv(F.scale(2, y)))
    return F.sub(F.sub(t, y), F.mul(slope, F.sub(s, x)))


def weil(E, P, Q, r):
    F = E.F
    num = normalized(E, P, Q, r)
    den = normalized(E, Q, P, r)
    assert num != F.zero and den != F.zero
    return F.scale((-1) ** r, F.mul(num, F.inv(den)))


class CountedField(Fq):
    """Count field API calls during the certificate evaluation."""

    def __init__(self, p, modulus):
        super().__init__(p, modulus)
        self.calls = Counter()

    def add(self, x, y):
        self.calls["add"] += 1
        return super().add(x, y)

    def sub(self, x, y):
        self.calls["sub"] += 1
        return super().sub(x, y)

    def mul(self, x, y):
        self.calls["mul"] += 1
        return super().mul(x, y)

    def scale(self, n, x):
        self.calls["scale"] += 1
        return super().scale(n, x)

    def inv(self, x):
        self.calls["inv"] += 1
        return super().inv(x)


def pairings():
    p = 11
    F = Fq(p, [1, 0, 1], "i")
    E = CurveFq(F, -1, 0)
    rational = points(CurveFq(Fq(p, [0, 1]), -1, 0))
    extended = points(E)
    torsion = [P for P in extended if E.mul(3, P) is None]
    assert (len(rational), len(extended), len(torsion)) == (12, 144, 9)

    i = (0, 1)
    P = ((4, 0), (4, 0))
    assert E.contains(P) and E.mul(3, P) is None
    Q = distortion(E, P, i)
    assert E.contains(Q) and E.mul(3, Q) is None
    assert Q not in [None, P, neg(E, P)]
    zeta = weil(E, P, Q, 3)
    assert zeta == (5, 3)
    assert F.pow(zeta, 3) == F.one and zeta != F.one
    results = Counter()
    for a, b in product(range(3), repeat=2):
        U = E.mul(a, P)
        V = E.mul(b, Q)
        value = weil(E, U, V, 3) if U is not None and V is not None else F.one
        orbit_product = value
        orbit_order = 1
        while orbit_product != F.one and orbit_order < 3:
            orbit_product = F.mul(orbit_product, value)
            orbit_order += 1
        assert orbit_product == F.one
        assert F.pow(value, 3) == F.one
        divisor_order = 1 if value == F.one else 3
        assert orbit_order == divisor_order
        assert value == F.pow(zeta, a * b)
        results[value] += 1
    report(61, sorted(results.items()))

    K = Fq(p, [2, -2, 1], "w")
    E_K = CurveFq(K, -1, 0)

    def to_K(x):
        return (x[0] - x[1]) % p, x[1]

    def point_to_K(point):
        return None if point is None else tuple(map(to_K, point))

    for curve, root in ((E, i), (E_K, (p - 1, 1))):
        same, opposite = [], []
        for T in torsion:
            S = T if curve is E else point_to_K(T)
            image = distortion(curve, S, root)
            assert curve.contains(S) and curve.mul(3, S) is None
            assert curve.contains(image)
            phi_frob = distortion(curve, frobenius(curve, S), root)
            assert frobenius(curve, image) == neg(curve, phi_frob)
            if frobenius(curve, S) == S:
                same.append(S)
            if frobenius(curve, S) == neg(curve, S):
                opposite.append(S)
        assert {distortion(curve, S, root) for S in same} == set(opposite)
        assert len(same) == len(opposite) == 3
    report(62, len(same), len(opposite), len(torsion))

    rational_ext = [None] + [((x[0], 0), (y[0], 0)) for x, y in rational[1:]]
    assert all(E.mul(6, T) is None for T in rational_ext)
    assert any(E.mul(2, T) is not None and E.mul(3, T) is not None for T in rational_ext)
    z2 = weil(E, ((0, 0), (0, 0)), ((1, 0), (0, 0)), 2)
    assert (embedding_degree(p, 2), embedding_degree(p, 3), embedding_degree(p, 12)) == (1, 2, 2)
    assert z2 == (10, 0)
    report(63, 12, 6, z2, zeta)

    inverse = F.pow(zeta, 2)

    def trace(v):
        return F.add(v, F.pow(v, p))

    def norm(v):
        return F.mul(v, F.pow(v, p))

    assert inverse != zeta
    assert trace(zeta) == trace(inverse) == (10, 0)
    assert norm(zeta) == norm(inverse) == norm(F.one) == F.one
    assert trace(F.one) == (2, 0)
    report(64, trace(F.one), trace(zeta), trace(inverse))

    simplified_bad, loop_bad = 0, 0
    for T in torsion[1:]:
        for R in extended:
            simplified_bad += R is None or normalized(E, T, R, 3) == F.zero
            if R is None:
                loop_bad += 1
                continue
            try:
                val, _ = miller(E, T, R, 3)
            except AssertionError as err:
                assert str(err) == "Q lies on an intermediate line"
                assert R in (T, neg(E, T))
                loop_bad += 1
            else:
                assert val == normalized(E, T, R, 3)
    assert (simplified_bad, loop_bad) == (16, 24)
    report(65, simplified_bad, loop_bad, (len(torsion) - 1) * len(extended))

    swapped = weil(E, Q, P, 3)
    assert swapped == inverse
    u = 2

    def scale(point):
        return F.scale(u * u, point[0]), F.scale(u**3, point[1])

    E_scaled = CurveFq(F, -(u**4), 0)
    assert all(E_scaled.contains(scale(T)) for T in (P, Q))
    assert weil(E_scaled, scale(P), scale(Q), 3) == zeta
    report(66, zeta, swapped, F.pow(inverse, 2))

    assert all((x*x + 1) % p and (x*x - 2*x + 2) % p for x in range(p))
    elements = tuple(product(range(p), repeat=2))
    for x, y in product(elements, repeat=2):
        assert to_K(F.add(x, y)) == K.add(to_K(x), to_K(y))
        assert to_K(F.mul(x, y)) == K.mul(to_K(x), to_K(y))
    counted_F = CountedField(p, [1, 0, 1])
    counted_K = CountedField(p, [2, -2, 1])
    assert weil(CurveFq(counted_F, -1, 0), P, Q, 3) == zeta
    assert weil(CurveFq(counted_K, -1, 0), point_to_K(P), point_to_K(Q), 3) == to_K(zeta)
    assert counted_F.calls == counted_K.calls
    report(67, to_K(zeta), dict(sorted(counted_F.calls.items())), len(elements)**2)

    bad = {None, P, neg(E, P)}
    kept = set(torsion) - bad
    assert len(kept) == 6 and bad <= set(rational_ext)
    report(68, Fraction(len(bad), len(torsion)), Fraction(len(bad), len(rational_ext)),
           Fraction(len(bad), len(extended)))

    unit = [v for v in elements if norm(v) == F.one]
    roots3 = [v for v in elements if F.pow(v, 3) == F.one]
    assert len(unit) == 12 and len(roots3) == 3 and i in unit and i not in roots3
    assert all(F.inv(v) == (v[0], -v[1] % p) for v in unit)
    assert norm((2, 1)) != F.one
    report(69, len(unit), len(roots3), i)


def prevalence():
    table = defaultdict(Counter)
    strata = defaultdict(Counter)
    for p in (11, 13, 17, 19):
        for a, b in product(range(p), repeat=2):
            if (4 * a**3 + 27 * b**2) % p == 0:
                continue
            n = len(ec_points(a, b, p)) + 1
            trace = p + 1 - n
            for r in (3, 5, 7):
                if n % r == 0:
                    k = embedding_degree(p, r)
                    table[k][trace == 0] += 1
                    strata[p, r][k] += 1
    assert all(len(counts) == 1 for counts in strata.values())
    result = [(k, c[True], c.total()) for k, c in sorted(table.items())]
    assert result == [(1, 0, 203), (2, 100, 266), (3, 0, 15), (4, 0, 100), (6, 0, 91)]
    report(70, result, sorted((p, r, next(iter(c)), c.total()) for (p, r), c in strata.items()))


if __name__ == "__main__":
    sampling()
    pairings()
    prevalence()
