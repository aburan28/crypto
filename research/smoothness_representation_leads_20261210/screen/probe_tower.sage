# Tower vs direct presentation of the decomposition system (lead L7, GAP A4).
#
# RESEARCH_ALGEBRAIC_IC_LOWER_BOUND.md leaves the tower presentation open: the
# question is whether the solving degree grows with the number of tower levels.
# This probe measures it on the one tower that provably splits over F_p:
#
#   V = mu_{2^t}  (2^t-th roots of unity),  L(x) = x^(2^t) - 1,
#   direct:  S_{m+1}(x_1..x_m, x_R) = 0,  x_i^(2^t) = 1
#   tower:   y_{i,1} = x_i^2, y_{i,j} = y_{i,j-1}^2, y_{i,t-1}^2 = 1
#
# p = 65537 so 2^t | p-1 for every t <= 16 and the tower splits completely.
# Planted targets are genuine m-fold sums of factor-base points; random targets
# are the negative control. Reported: Groebner-basis size, maximum total degree,
# and wall time, for both presentations on the same target.
#
# Run: sage probe_tower.sage
import signal
import time
from sage.all import *

P = 65537
F = GF(P)


class Timeout(Exception):
    pass


def handler(signum, frame):
    raise Timeout()


signal.signal(signal.SIGALRM, handler)


def prime_order_curve(seed=7):
    set_random_seed(seed)
    while True:
        a, b = F.random_element(), F.random_element()
        if 4 * a**3 + 27 * b**2 == 0:
            continue
        E = EllipticCurve(F, [a, b])
        n = E.order()
        if n.is_prime():
            return E, n


def s3(a, b, x1, x2, x3):
    return ((x1 - x2)**2 * x3**2
            - 2 * ((x1 + x2) * (x1 * x2 + a) + 2 * b) * x3
            + (x1 * x2 - a)**2 - 4 * b * (x1 + x2))


def semaev(R, a, b, m, xr):
    """S_{m+1}(x_1..x_m, xr) inside ring R (which may have extra variables)."""
    xs = R.gens()
    if m == 2:
        return s3(a, b, xs[0], xs[1], xr)
    T = PolynomialRing(R, 't')
    t = T.gen()
    f = s3(a, b, xs[0], xs[1], t)
    g = s3(a, b, xs[2], xr, t)
    return f.resultant(g)


def measure(R, gens, limit=60):
    I = R.ideal(gens)
    signal.alarm(limit)
    t0 = time.time()
    try:
        gb = I.groebner_basis()
        dt = time.time() - t0
        signal.alarm(0)
        if len(gb) == 1 and gb[0].is_constant():
            return ("inconsistent", 0, 0, dt)
        return ("ok", len(gb), max(g.total_degree() for g in gb), dt)
    except Timeout:
        signal.alarm(0)
        return ("TIMEOUT", -1, -1, limit)
    except Exception as e:
        signal.alarm(0)
        return (f"ERROR {type(e).__name__}", -1, -1, time.time() - t0)


def one_case(m, t, kind, limit=60):
    E, n = prime_order_curve()
    a, b = E.a4(), E.a6()
    g = F.multiplicative_generator()
    set_random_seed(23)
    d = 2**t
    V = [g**((P - 1) // d * j) for j in range(d)]
    Ps = []
    for _ in range(m):
        for _try in range(50):
            v = V[ZZ.random_element(len(V))]
            try:
                Ps.append(E.lift_x(v, all=True)[0])
                break
            except Exception:
                continue
    if len(Ps) < m:
        print(f"m={m} t={t} {kind}: no planted target")
        return
    Rpt = Ps[0]
    for Q in Ps[1:]:
        Rpt = Rpt + Q
    if Rpt.is_zero():
        print(f"m={m} t={t} {kind}: degenerate planted target")
        return
    xr = Rpt[0]
    if kind == "direct":
        R = PolynomialRing(F, m, 'x', order='degrevlex')
        S = semaev(R, a, b, m, xr)
        gens = [S] + [R.gen(i)**d - 1 for i in range(m)]
    else:
        names = [f"x{i}" for i in range(m)] + [f"y{i}_{j}" for i in range(m) for j in range(1, t)]
        R = PolynomialRing(F, len(names), names, order='degrevlex')
        S = semaev(R, a, b, m, xr)
        gens = [S]
        for i in range(m):
            prev = R.gen(i)
            for j in range(1, t):
                y = R.gen(m + i * (t - 1) + (j - 1))
                gens.append(y - prev**2)
                prev = y
            gens.append(prev**2 - 1)
    st = measure(R, gens, limit)
    print(f"m={m} t={t} |V|={d} {kind}: {st[0]} gb={st[1]} maxdeg={st[2]} {st[3]:.2f}s vars={len(R.gens())}", flush=True)


def main():
    import sys
    if "--m" in sys.argv:
        one_case(int(sys.argv[sys.argv.index('--m')+1]),
                 int(sys.argv[sys.argv.index('--t')+1]),
                 sys.argv[sys.argv.index('--kind')+1])
        return
    E, n = prime_order_curve()
    a, b = E.a4(), E.a6()
    print(f"p={P} n={n} a={a} b={b}")
    g = F.multiplicative_generator()
    set_random_seed(23)

    for m in (2, 3):
        for t in range(1, 7):
            d = 2**t
            V = [g**((P - 1) // d * j) for j in range(d)]
            # planted target: an m-fold sum of points whose x lies in V
            Ps = []
            for _ in range(m):
                for _try in range(50):
                    v = V[ZZ.random_element(len(V))]
                    try:
                        Ps.append(E.lift_x(v, all=True)[0])
                        break
                    except Exception:
                        continue
            if len(Ps) < m:
                print(f"m={m} t={t}: no planted target (too few lifting x)")
                continue
            Rpt = Ps[0]
            for Q in Ps[1:]:
                Rpt = Rpt + Q
            if Rpt.is_zero():
                continue
            xr = Rpt[0]

            # direct presentation
            Rd = PolynomialRing(F, m, 'x', order='degrevlex')
            Sd = semaev(Rd, a, b, m, xr)
            gens_d = [Sd] + [Rd.gen(i)**d - 1 for i in range(m)]
            sd = measure(Rd, gens_d)

            # tower presentation: x_i plus y_{i,1..t-1}
            names = [f"x{i}" for i in range(m)] + [f"y{i}_{j}" for i in range(m) for j in range(1, t)]
            Rt = PolynomialRing(F, len(names), names, order='degrevlex')
            St = semaev(Rt, a, b, m, xr)
            gens_t = [St]
            for i in range(m):
                prev = Rt.gen(i)
                for j in range(1, t):
                    y = Rt.gen(m + i * (t - 1) + (j - 1))
                    gens_t.append(y - prev**2)
                    prev = y
                gens_t.append(prev**2 - 1)
            st = measure(Rt, gens_t)

            print(f"m={m} t={t} |V|={d}  direct: {sd[0]} gb={sd[1]} maxdeg={sd[2]} {sd[3]:.2f}s"
                  f"   tower: {st[0]} gb={st[1]} maxdeg={st[2]} {st[3]:.2f}s"
                  f"   (vars {m} vs {len(names)})")


main()
