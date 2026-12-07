#!/usr/bin/env sage
# Filer's independent re-check for the corrective note (REVIEW.md beside
# this file). Deterministic (fixed seed). Writes FS_CHECK_RESULTS.json.
#
# C1   the m-point determinant identity, on a second curve (the reviewed
#      session used F_1000003, y^2 = x^3 + 7; this file uses a = -3):
#      jets in the Weierstrass-derivative basis (1, wp, wp', ..., wp^(m-2))
#      with D = d/dz = 2y d/dx reduced by y^2 = x^3 + a x + b, which spans
#      L(mO); det = 0 exactly on sum-O tuples, det != 0 on random tuples.
# CTRL the uniform-matroid control: the Vandermonde determinant of a
#      rational normal curve never vanishes on distinct points, so that
#      structure cannot produce the sum-O vanishing.
# C3n  m = 3 elimination, numerical: Semaev's S_3 vanishes exactly when
#      the x-triple lifts to a collinear (sum-O) triple.
# C3s  m = 3 elimination, exact: eliminating y_3, y_2, y_1 from the
#      collinearity determinant by resultants (with y_i^2 = x_i^3 + a x_i + b)
#      yields a polynomial whose irreducible factors are S_3 and the
#      differences x_i - x_j; S_3 has degree 2 = 2^(3-2) in each variable.

import json
import random as pyrandom
from sage.all import GF, EllipticCurve, ZZ, QQ, Integer, PolynomialRing, matrix

P = 1000003
SEED = 20261205
NT = 200  # tuples per cell


def instance():
    for b in (17, 5, 23, 41):
        E = EllipticCurve(GF(P), [-3, b])
        gs = E.gens()
        if gs:
            return -3, b, E, gs[0]
    raise RuntimeError("no cyclic instance found")


def wp_basis(Fp, Q, a, b, m):
    """(1, wp, wp', ..., wp^(m-2)) as polynomials reduced by the curve,
    with D = 2y d/dx. wp = x up to the additive constant absorbed by the
    leading 1 (a column operation)."""
    (x, y) = Fp.gens()
    rel = y ** 2 - x ** 3 - a * x - b
    basis = [Fp(1)]
    f = x
    basis.append(f)
    for _ in range(m - 2):
        # d/dz = dx/dz * d/dx with y a function of x:
        #   D(g) = 2y * g_x + 2y * y'(x) * g_y = 2y g_x + (3x^2 + a) g_y
        f = Fp(f)
        g = 2 * y * f.derivative(x) + (3 * x ** 2 + a) * f.derivative(y)
        g = Q(g).lift()
        basis.append(g)
        f = g
    return basis


def main():
    out = {"p": int(P), "seed": SEED, "n_tuples": NT, "errors": []}
    a, b, E, G = instance()
    n = int(E.order())
    out["curve"] = {"a": int(a), "b": int(b), "order": int(n),
                    "generator_order": int(G.order())}
    Fp = PolynomialRing(GF(P), names=("x", "y"))
    (x, y) = Fp.gens()
    Q = Fp.quotient(y ** 2 - x ** 3 - a * x - b)
    rng = pyrandom.Random(int(SEED))

    def rpt():
        return ZZ(rng.randrange(1, int(n))) * G

    def distinct(pts):
        return len(set(pts)) == len(pts) and not any(Pt.is_zero()
                                                     for Pt in pts)

    # C1: determinant identity
    c1 = {}
    for m in (3, 4, 5):
        basis = wp_basis(Fp, Q, a, b, m)

        def jets(Pt):
            return [int(g.subs(x=Pt[0], y=Pt[1])) for g in basis]

        zero_on_sumO = 0
        trials = 0
        while trials < NT:
            pts = [rpt() for _ in range(m - 1)]
            last = -(sum(pts))
            pts.append(last)
            if not distinct(pts):
                continue
            trials += 1
            if matrix(GF(P), [jets(Pt) for Pt in pts]).det() == 0:
                zero_on_sumO += 1
        nonzero_on_random = 0
        trials = 0
        while trials < NT:
            pts = [rpt() for _ in range(m)]
            if not distinct(pts):
                continue
            trials += 1
            if matrix(GF(P), [jets(Pt) for Pt in pts]).det() != 0:
                nonzero_on_random += 1
        c1["m%d" % m] = {"sumO_det_zero": zero_on_sumO,
                         "random_det_nonzero": nonzero_on_random,
                         "basis_degrees": [[int(g.degree(x)), int(g.degree(y))]
                                           for g in basis]}
    out["C1_identity"] = c1

    # CTRL: Vandermonde never vanishes on distinct points
    van = 0
    for _ in range(500):
        ts = rng.sample(range(1, int(P)), 5)
        M = matrix(GF(P), [[GF(P)(t) ** j for j in range(5)] for t in ts])
        if M.det() != 0:
            van += 1
    out["CTRL_vandermonde_m5_nonzero"] = van

    # C3n: Semaev S_3 numerically
    def S3(x1, x2, x3):
        x1, x2, x3 = GF(P)(x1), GF(P)(x2), GF(P)(x3)
        return (x1 * x2 + x2 * x3 + x3 * x1 - a) ** 2 \
            - 4 * (x1 + x2 + x3) * (x1 * x2 * x3 + b)

    c3n = {"sumO_S3_zero": 0, "random_S3_nonzero": 0}
    trials = 0
    while trials < NT:
        P1, P2 = rpt(), rpt()
        P3 = -(P1 + P2)
        if not distinct([P1, P2, P3]):
            continue
        trials += 1
        if S3(P1[0], P2[0], P3[0]) == 0:
            c3n["sumO_S3_zero"] += 1
    for _ in range(NT):
        if S3(rpt()[0], rpt()[0], rpt()[0]) != 0:
            c3n["random_S3_nonzero"] += 1
    out["C3_numeric_S3"] = c3n

    # C3s: exact elimination by resultants (m = 3)
    R = PolynomialRing(QQ, names=("x1", "x2", "x3", "y1", "y2", "y3",
                                   "a", "b"))
    (x1, x2, x3, y1, y2, y3, aa, bb) = R.gens()
    f1 = x1 ** 3 + aa * x1 + bb
    f2 = x2 ** 3 + aa * x2 + bb
    f3 = x3 ** 3 + aa * x3 + bb
    # collinearity determinant of (1, x_i, y_i)
    Dm = (x2 - x1) * y3 - (x3 - x1) * y2 + (x3 - x2) * y1
    # substitute y3 = ((x3-x1) y2 - (x3-x2) y1) / (x2-x1) into y3^2 = f3
    E1 = ((x3 - x1) * y2 - (x3 - x2) * y1) ** 2 - (x2 - x1) ** 2 * f3
    E2 = E1.resultant(y2 ** 2 - f2, y2)
    E3 = E2.resultant(y1 ** 2 - f1, y1)
    S3p = (x1 * x2 + x2 * x3 + x3 * x1 - aa) ** 2 \
        - 4 * (x1 + x2 + x3) * (x1 * x2 * x3 + bb)
    fac = E3.factor()
    facs = [str(g) for (g, e) in fac]
    def describe(g):
        if g.divides(S3p):
            return "S3"
        for (u, v) in ((x1, x2), (x2, x3), (x3, x1)):
            if g.divides(u - v):
                return str(u - v)
        return "other"

    out["C3_exact_elimination"] = {
        "E3_total_degree": int(E3.degree()),
        "S3_divides_E3": bool(S3p.divides(E3)),
        "S3_degree_each_x": [int(S3p.degree(v)) for v in (x1, x2, x3)],
        "S3_multiplicity_in_E3": int(next((e for (g, e) in fac
                                           if g.divides(S3p)), 0)),
        "factors": [{"which": describe(g), "multiplicity": int(e),
                     "total_degree": int(g.degree())} for (g, e) in fac],
        "unit": str(fac.unit()),
    }

    def plain(o):
        if isinstance(o, Integer):
            return int(o)
        return str(o)

    with open("FS_CHECK_RESULTS.json", "w") as fp:
        json.dump(out, fp, indent=1, sort_keys=True, default=plain)
    print("curve", out["curve"])
    for k, v in c1.items():
        print(k, v["sumO_det_zero"], "/", NT, "sum-O det=0;",
              v["random_det_nonzero"], "/", NT, "random det!=0")
    print("CTRL vandermonde nonzero:", van, "/ 500")
    print("C3 numeric:", c3n)
    ce = out["C3_exact_elimination"]
    print("C3 exact: S3 | E3:", ce["S3_divides_E3"],
          "mult", ce["S3_multiplicity_in_E3"],
          "degS3", ce["S3_degree_each_x"], "factors", len(facs))


main()
