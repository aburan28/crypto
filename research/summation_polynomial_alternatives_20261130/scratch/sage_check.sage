# Scratch check, uncertified (no identity.certificate/v1), not reproducible from the repository.
import time, random
t0 = time.time()
def P(*a):
    print(*a, flush=True)

# ---------- (C2) Legendre S3 in elementary symmetric functions (FHJRV Table 2 says 5 terms) ----------
def legendre_S3(lam0, FF):
    L = FF(lam0)
    a2, a4, a6 = -(1 + L), L, FF(0)            # y^2 = x(x-1)(x-L) = x^3 + a2 x^2 + a4 x
    s = -a2 / 3
    aS = a4 - a2**2 / 3                         # x = X + s  =>  Y^2 = X^3 + aS X + bS
    bS = 2 * a2**3 / 27 - a2 * a4 / 3 + a6
    T = FF['T'].gen()
    assert (T + s)**3 + a2 * (T + s)**2 + a4 * (T + s) == T**3 + aS * T + bS, "short-model change is wrong"
    Q = FF['U1,U2,U3']
    U1, U2, U3 = Q.gens()
    def S3s(u, v, w):                           # Semaev's third summation polynomial, short Weierstrass
        return (u - v)**2 * w**2 - 2 * ((u + v) * (u * v + aS) + 2 * bS) * w + (u * v - aS)**2 - 4 * bS * (u + v)
    return Q, S3s(U1 - s, U2 - s, U3 - s), L, (a2, a4)
mons = lambda v1, v2, v3: (v2**2, v1 * v3, v2, v3, 1)      # degree-4 symmetric, no e1-term expected (a6 = 0)
for lam0, FF in [(2, GF(1009)), (3, GF(1009)), (5, GF(1009)), (5, QQ)]:
    Q, Snum, L, (a2, a4) = legendre_S3(lam0, FF)
    rows, rhs = [], []
    for trip in [(1, 2, 3), (4, 5, 6), (7, 8, 9), (1, 3, 5), (2, 4, 8), (9, 7, 1)]:
        t1, t2, t3 = [FF(v) for v in trip]
        rows.append(list(mons(t1 + t2 + t3, t1 * t2 + t1 * t3 + t2 * t3, t1 * t2 * t3)))
        rhs.append(Snum(t1, t2, t3))
    coef = Matrix(FF, rows).solve_right(vector(FF, rhs))
    fhjrv = FF(1) / coef[0] * vector(FF, [1, -4, 2 * L, -4 * (L + 1), L**2])        # FHJRV Sem3, scaled
    ky = FF(1) / coef[0] * vector(FF, [1, -4, -2 * L, 4 * (L + 1), L**2])            # general-Weierstrass form (b-invariants)
    def chk_at(t1, t2, t3):
        t1, t2, t3 = FF(t1), FF(t2), FF(t3)
        return sum(coef[i] * mons(t1 + t2 + t3, t1 * t2 + t1 * t3 + t2 * t3, t1 * t2 * t3)[i] for i in range(5)) == Snum(t1, t2, t3)
    chk, chk2 = chk_at(11, 21, 31), chk_at(3, 17, 23)
    P("C2 lambda=%s over %s: (e2^2, e1e3, e2, e3, 1) = %s ; nonzero=%d ; == FHJRV Sem3 (up to scalar): %s ; == b-invariant form: %s ; checks %s %s" %
      (lam0, ("GF(%d)" % FF.order() if FF.characteristic() else "QQ"), [str(c)[:10] for c in coef], sum(1 for c in coef if c != 0), coef == fhjrv, coef == ky, chk, chk2))
P("   t=%.1fs" % (time.time() - t0))

# ---------- (E) characteristic 2: Koblitz curve Kummer line (Gaudry--Lubicz K(1:b'), b' = 1) ----------
F2 = GF(2**13, 't')
random.seed(int(1))
for aa in [F2(0), F2(1)]:
    E = EllipticCurve(F2, [1, aa, 0, 0, 1])               # y^2 + xy = x^3 + aa x^2 + 1
    T = E(0, 1)
    P("E(a=%s): order=%d  2T=%s  (4 | order)=%s" % (aa, E.order(), 2 * T, E.order() % 4 == 0))
    pts = []
    tries = 0
    while len(pts) < 40 and tries < 400:
        tries += 1
        x = F2.random_element()
        if x == 0:
            continue
        try:
            Q_ = E.lift_x(x)
        except ValueError:
            continue
        pts.append(Q_)
    ok_dbl = ok_tau = n = ok_tau2 = 0
    for Q_ in pts:
        x = Q_[0]
        n += 1
        ok_dbl += ((2 * Q_)[0] == x**2 + x**-2)
        ok_tau += ((Q_ + T)[0] == 1 / x)
        ok_tau2 += ((Q_ + T)[0] == 1 / x**2)
    P("   a=%s: sampled %d points ; x(2P)=x^2+x^-2 holds %d/%d ; x(P+T)=1/x holds %d/%d ; x(P+T)=1/x^2 holds %d/%d" % (aa, len(pts), ok_dbl, n, ok_tau, n, ok_tau2, n))
    ok_da = ok_sum = m = 0
    for A_ in pts[:20]:
        for B_ in pts[:20]:
            D = A_ - B_
            if D[0] == 0:
                continue
            m += 1
            xA, xB, xD, xS = A_[0], B_[0], D[0], (A_ + B_)[0]
            ok_da += (xS == (xA * xB + 1)**2 / (xD * (xA + xB)**2))
            ok_sum += (xS + xD == xA * xB / (xA + xB)**2)
    P("   a=%s: Kummer differential addition x(P+Q)=(xP*xQ+1)^2/(xD*(xP+xQ)^2), D=P-Q, holds %d/%d ; x(P+Q)+x(P-Q)=xP*xQ/(xP+xQ)^2 holds %d/%d" % (aa, ok_da, m, ok_sum, m))
P("E  t=%.1fs" % (time.time() - t0))
