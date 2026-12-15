# Sage probe: solving degree of the direct Semaev presentation (lead L7).
#
# For a target R, the system is
#     S_{m+1}(x_1..x_m, x_R) = 0,   L(x_i) = 0,  L = prod_{a in V} (X - a)
# with V the factor-base abscissae. Reports, per target: whether the system is
# inconsistent, the size and maximum total degree of a degrevlex Groebner basis,
# and the wall time.
#
# This is the *direct* presentation of RESEARCH_ALGEBRAIC_IC_LOWER_BOUND.md
# section 1, whose cost is already bounded below there. The probe is an
# instrument check on that model, not a new bound.
#
# Run: sage probe_semaev.sage
import signal
import time
from sage.all import *


def s3_poly(a, b, x1, x2, x3):
    return ((x1 - x2)**2 * x3**2
            - 2 * ((x1 + x2) * (x1 * x2 + a) + 2 * b) * x3
            + (x1 * x2 - a)**2 - 4 * b * (x1 + x2))


class Timeout(Exception):
    pass


def handler(signum, frame):
    raise Timeout()


signal.signal(signal.SIGALRM, handler)


def prime_order_curve(p, seed=7):
    F = GF(p)
    set_random_seed(seed)
    while True:
        a, b = F.random_element(), F.random_element()
        if 4 * a**3 + 27 * b**2 == 0:
            continue
        E = EllipticCurve(F, [a, b])
        n = E.order()
        if n.is_prime():
            return E, n


def run(p, m, targets=4, limit=60):
    E, n = prime_order_curve(p)
    F = GF(p)
    a, b = E.a4(), E.a6()
    B = max(2, round(p ** (1.0 / 3.0)))
    V = [x for x in range(1, B + 1) if F(x**3 + a * x + b).is_square()]

    A = PolynomialRing(F, m + 1, 'x', order='degrevlex')
    xs = A.gens()
    U = PolynomialRing(F, 'u')
    u = U.gen()
    L = U(1)
    for v in V:
        L *= (u - v)
    Ls = [A(L(xs[i])) for i in range(m)]

    if m == 2:
        Sm = s3_poly(a, b, xs[0], xs[1], xs[2])
    else:
        T = PolynomialRing(A, 't')
        t = T.gen()
        f = T(s3_poly(a, b, xs[0], xs[1], A(0))) + 0  # placeholder, replaced below
        # build S3(x1,x2,t) and S3(x3,x4,t) directly in T
        f = ((xs[0] - xs[1])**2 * t**2
             - 2 * ((xs[0] + xs[1]) * (xs[0] * xs[1] + a) + 2 * b) * t
             + (xs[0] * xs[1] - a)**2 - 4 * b * (xs[0] + xs[1]))
        g = ((xs[2] - xs[3])**2 * t**2
             - 2 * ((xs[2] + xs[3]) * (xs[2] * xs[3] + a) + 2 * b) * t
             + (xs[2] * xs[3] - a)**2 - 4 * b * (xs[2] + xs[3]))
        Sm = f.resultant(g)  # in A, variables x1..x4
    print(f"p={p} n={n} m={m} B={B} |V|={len(V)} degL={L.degree()} "
          f"degS_total={Sm.total_degree()} degS_per_var={[Sm.degree(x) for x in xs[:m+1]]}")

    set_random_seed(11)
    for k in range(targets):
        planted = (k % 2 == 0)
        if planted:
            # a target that IS an m-fold sum of factor-base points
            Ps = []
            for i in range(m):
                v = V[ZZ.random_element(len(V))]
                Ps.append(E.lift_x(F(v), all=True)[0])
            Rpt = Ps[0]
            for Q in Ps[1:]:
                Rpt = Rpt + Q
            if Rpt.is_zero():
                continue
            xr = Rpt[0]
        else:
            xr = E.random_point()[0]
        gens = [Sm(*list(xs[:m]) + [xr])] + Ls
        I = A.ideal(gens)
        signal.alarm(limit)
        t0 = time.time()
        try:
            gb = I.groebner_basis()
            dt = time.time() - t0
            signal.alarm(0)
            tag = "planted" if planted else "random "
            if len(gb) == 1 and gb[0].is_constant():
                print(f"  target {k} ({tag}): inconsistent, {dt:.2f}s")
            else:
                dmax = max(g.total_degree() for g in gb)
                print(f"  target {k} ({tag}): gb size {len(gb)}, max degree {dmax}, {dt:.2f}s")
        except Timeout:
            signal.alarm(0)
            print(f"  target {k}: TIMEOUT after {limit}s")
        except Exception as e:
            signal.alarm(0)
            print(f"  target {k}: ERROR {type(e).__name__}: {e}")


for p in (101, 1009, 10007):
    for m in (2, 3):
        try:
            run(p, m)
        except Exception as e:
            print(f"p={p} m={m}: SETUP ERROR {type(e).__name__}: {e}")
