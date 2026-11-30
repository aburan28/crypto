# Scratch check, uncertified (no identity.certificate/v1), not reproducible from the repository.
import time, random
t0 = time.time()

# ---------- (C1) monomial counts of Semaev polynomials with the target specialised ----------
p = 1009
F = GF(p)
a, b = F(3), F(5)             # y^2 = x^3 + 3x + 5 over F_1009
R = PolynomialRing(F, 'x1,x2,x3,x4')
x1, x2, x3, x4 = R.gens()
def S3g(u, v, w, a4, a6):     # Semaev's third summation polynomial for y^2 = x^3 + a4 x + a6
    return (u - v)**2 * w**2 - 2 * ((u + v) * (u * v + a4) + 2 * a6) * w + (u * v - a4)**2 - 4 * a6 * (u + v)
S3_ = S3g(x1, x2, x3, a, b)
print("C1 S3: monomials(3 vars)=%d per-var deg=%s total=%d" % (len(S3_.monomials()), [S3_.degree(v) for v in (x1, x2, x3)], S3_.total_degree()))
S4 = S3g(x1, x2, x3, a, b).resultant(S3g(x3, x4, F(7), a, b), x3)      # target specialised to 7 -> 3 free variables
print("C1 S4(x_R=7): monomials=%d per-var deg=%s total=%d  (dense box 5^3=%d)" % (len(S4.monomials()), [S4.degree(v) for v in (x1, x2, x4)], S4.total_degree(), 125))
print("   t=%.1fs" % (time.time() - t0))

# ---------- (C2) Legendre S3 in elementary symmetric functions (FHJRV Table 2 says 5 terms) ----------
def legendre_S3(lam0, FF):
    L = FF(lam0)
    a2, a4, a6 = -(1 + L), L, FF(0)            # y^2 = x(x-1)(x-L) = x^3 + a2 x^2 + a4 x
    s = -a2 / 3
    aS = a4 - a2**2 / 3                         # x = X + s  =>  Y^2 = X^3 + aS X + bS
    bS = 2 * a2**3 / 27 - a2 * a4 / 3 + a6
    T = FF['T'].gen()
    assert (T + s)**3 + a2 * (T + s)**2 + a4 * (T + s) == T**3 + aS * T + bS
    P = FF['U1,U2,U3']
    U1, U2, U3 = P.gens()
    return P, S3g(U1 - s, U2 - s, U3 - s, aS, bS), L
mons = lambda v1, v2, v3: (v2**2, v1 * v3, v2, v3, 1)      # degree 4 symmetric in 3 vars: e2^2, e1 e3, e2, e3, 1
for lam0, FF in [(2, GF(1009)), (3, GF(1009)), (5, GF(1009)), (5, QQ)]:
    P, Snum, L = legendre_S3(lam0, FF)
    rows, rhs = [], []
    for trip in [(1, 2, 3), (4, 5, 6), (7, 8, 9), (1, 3, 5), (2, 4, 8), (9, 7, 1)]:
        t1, t2, t3 = [FF(v) for v in trip]
        rows.append(list(mons(t1 + t2 + t3, t1 * t2 + t1 * t3 + t2 * t3, t1 * t2 * t3)))
        rhs.append(Snum(t1, t2, t3))
    coef = Matrix(FF, rows).solve_right(vector(FF, rhs))
    ref = (-4 * L, 1, 2 * L, -4 * (L + 1), L**2)          # coefficients of FHJRV Sem3 = e2^2 - 4 e1 e3 + 2 e2 lam - 4 e3 (1+lam) + lam^2
    ratios = [coef[i] / ref[i] for i in range(5)]
    chk = sum(coef[i] * mons(FF(11), FF(21), FF(31))[i] for i in range(5)) == Snum(FF(11), FF(21), FF(31))
    print("C2 lambda=%s over %s: nonzero coefficients=%d ; ratio to FHJRV Sem3 (should be one common constant) = %s ; check at (11,21,31): %s" %
          (lam0, ("GF(%d)" % FF.order() if FF.characteristic() else "QQ"), sum(1 for c in coef if c != 0), [str(r)[:8] for r in ratios], chk))
print("   t=%.1fs" % (time.time() - t0))

# ---------- (E) characteristic 2: Koblitz curve Kummer line ----------
F2 = GF(2**13, 't')
random.seed(int(1))
for aa in [F2(0), F2(1)]:
    E = EllipticCurve(F2, [1, aa, 0, 0, 1])               # y^2 + xy = x^3 + aa x^2 + 1
    T = E(0, 1)
    print("E(a=%s): order=%d  2T=%s  (4 | order)=%s  [full rational 2-torsion: %s]" % (aa, E.order(), 2 * T, E.order() % 4 == 0, E.abelian_group().invariants()))
    pts = []
    while len(pts) < 40:
        x = F2.random_element()
        if x == 0:
            continue
        c = (x**3 + aa * x**2 + 1) / x**2                  # need u^2 + u = c,  y = x*u
        u = c
        for _ in range(13):
            u = c + u**2
        if u**2 + u == c:
            pts.append(E(x, x * u))
    ok_dbl = ok_tau = n = 0
    for P_ in pts:
        x = P_[0]
        n += 1
        ok_dbl += ((2 * P_)[0] == x**2 + x**-2)
        ok_tau += ((P_ + T)[0] == 1 / x)
    print("   a=%s: x(2P)=x^2+x^-2 holds %d/%d ; x(P+T)=1/x holds %d/%d" % (aa, ok_dbl, n, ok_tau, n))
    ok_da = m = 0
    for P_ in pts[:20]:
        for Q in pts[:20]:
            D = P_ - Q
            if D[0] == 0:
                continue
            m += 1
            xP, xD = P_[0], D[0]
            ok_da += ((P_ + Q)[0] == (xP * xD + 1)**2 / (xD * (xP + xD)**2))
    print("   a=%s: Kummer differential addition x(P+Q)=(xP*xD+1)^2/(xD*(xP+xD)^2) holds %d/%d" % (aa, ok_da, m))
print("E  t=%.1fs" % (time.time() - t0))
