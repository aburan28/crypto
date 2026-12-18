#!/usr/bin/env python3
"""Stage (b): the integral Tate formulas (tate.tex eq:tatenet, eq:tatequot).

The coordinate change x = gamma^2 X + r, y = gamma^3 Y + w gamma^2 X + z
from the Tate curve

    Y^2 + XY = X^3 + A_4(t) X + A_6(t),   A_4 = -5 S_3(t),
    A_6 = -(5 S_3 + 7 S_5)/12,   S_j(t) = sum_a a^j t^a / (1 - t^a)

to the family curve E_S is solved by the five-coefficient recursion of
tate.tex (lines 65-71).  The Jacobian at (gamma,w,r,z,t) = (1,0,0,0,0)
is the constant unimodular matrix diag(-1,-1,1,-1,1), so each order n
in k[[S]] is a triangular linear solve:

    t_n = -R5 / kappa6(n),   z_n = R4 + 5 kappa3(n) t_n,
    r_n = -R3 - 2 z_n,       w_n = R2 + 3 r_n,   gamma_n = R1 + 2 w_n,

where R_i is the order-n part of the i-th equation with the order-n
unknowns set to zero, and

    kappa_f(n) = [t_n] f(t(S)) = s_f(1) = 1

is the coefficient of t_n in [S^n] f(t(S)): t_n occurs in [S^n] t^m only
for m = 1 (the other m-1 indices would have to sum to zero), so kappa is
constant in n, matching the paper's constant unimodular Jacobian.  For
f = S_3, S_5: kappa_f = 1 and kappa6 = (5+7)/12 = 1.  Verified at order
1: t_1 = -1, z_1 = -4, r_1 = 8, w_1 = 24, gamma_1 = 0 mod 47, matching
t(S) = -S + O(S^2).

Then U_j(S) solves x_j(S) = gamma^2 X(U_j, t) + r with U_j(0) chosen in
{u_j, 1/u_j} by the ordinate condition Y(U_j(0),0) = Yp_j(0) (the +
Hensel y branch; X(U,0) is U -> 1/U invariant, so the x equation alone
does not pin the branch -- for the toy the signs are mixed, seeds
(24, 3) = (1/u_0, u_1)), by Newton iteration in k[[S]] (initial
derivative (1+u)/(1-u)^3 a unit).  With T_l = l(l-1)/2,

    Theta(Z,t) = sum_{l in Z} (-1)^l t^{T_l} Z^l,
    Lambda(t)  = prod_{a>=1} (1-t^a)^3,
    J(Z,t)     = Theta(Z,t)/(1-Z) = prod_{a>=1} (1-t^a)(1-t^a Z)(1-t^a/Z)
                 (Jacobi triple product; no singularity even at Z(0)=1),
    H_b(Z,t)   = Theta(Z^b,t)/Theta(Z,t)
               = (1+Z+...+Z^{b-1}) J(Z^b,t) J(Z,t)^{-1},

and with A_j(v) = 2 v_j^2 - v_j sum_i v_i, B_ij(v) = v_i v_j,
D_v = sum_j A_j + sum_{i<j} B_ij, Z_v^* = prod_j U_j^{v_j},

    G_v^* = prod_j Theta(U_j,t)^{A_j(v)} prod_{i<j} Theta(U_i U_j,t)^{v_i v_j},

    W_v     = (gamma Lambda)^{D_v-1} prod_j U_j^{T_{v_j}} (G_v^*)^{-1}
              Theta(Z_v^*, t)                                            (5.tatenet)
    C_{b,v} = (gamma Lambda)^{(b^2-1)D_v} prod_j U_j^{T_{b v_j}-T_{v_j}}
              (G_v^*)^{1-b^2} H_b(Z_v^*, t)                              (5.tatequot)

are compared against the family net (family.py) evaluated on the branch
(Y_i^{+}(S)) as power series in S, modulo S^prec.  The identities are
coefficientwise theorems (tate.tex proof), so agreement to prec
coefficients cross-validates the net recursion, the Tate recursion and
the branch specialisation simultaneously.  Canaries: W_{e_j} = 1 and
W_{2e_j} = Z_j on the branch.
"""

from s5core import padd, psub, pmul, pscale
from tate_series import ps_trunc, pmul_t, ps_inv, hensel_sqrt, branches


# --------------------------------------------------------------- helpers
def _pow_series(A, k, p, prec):
    """A^k modulo S^prec for a unit series A (k >= 0), repeated squaring."""
    r = [1] + [0] * (prec - 1)
    b = ps_trunc(A, prec)
    while k:
        if k & 1:
            r = ps_trunc(pmul(r, b, p), prec)
        b = ps_trunc(pmul(b, b, p), prec)
        k >>= 1
    return r


def _neg(A, p):
    return tuple(((-c) % p) for c in A) if isinstance(A, tuple) else \
        [(-c) % p for c in A]


# --------------------------------------------- Tate recursion for (g,w,r,z,t)
def _s_j_coeffs(j, n):
    """[t^m] S_j for m = 1..n: s_j(m) = sum_{a|m} a^j."""
    out = []
    for m in range(1, n):
        out.append(sum(a ** j for a in range(1, m + 1) if m % a == 0))
    return out


def tate_recursion(fam, p, prec, verify=True):
    """Solve the five equations order by order; return (gS,wS,rS,zS,tS)."""
    n_max = prec
    s3 = _s_j_coeffs(3, n_max + 1)
    s5 = _s_j_coeffs(5, n_max + 1)
    # A_4 = -5 S_3(t), A_6 = -(5 S_3 + 7 S_5)/12 as series in S.
    # t(S) built incrementally; kappa_f(n) uses t_1 = -1.
    gS = [0] * prec
    wS = [0] * prec
    rS = [0] * prec
    zS = [0] * prec
    tS = [0] * prec
    gS[0], wS[0], rS[0], zS[0], tS[0] = 1, 0, 0, 0, 0
    a1, a2, a3, a4, a6 = fam.a1S, fam.a2S, fam.a3S, fam.a4S, fam.a6S

    def coef(A, n):
        return A[n] % p if n < len(A) else 0

    for n in range(1, prec):
        # zero the order-n unknowns; evaluate the order-n part of each F_i
        t0 = tS + [0]
        # S_3(t(S)), S_5(t(S)) with t_n = 0
        tpow = [[1] + [0] * (prec - 1)]
        for m in range(1, prec):
            tpow.append(ps_trunc(pmul(tpow[-1], t0, p), prec))
        S3 = [0] * prec
        S5 = [0] * prec
        for m in range(1, prec):
            if s3[m - 1]:
                S3 = padd(S3, pscale(tpow[m], s3[m - 1], p), p)
            if s5[m - 1]:
                S5 = padd(S5, pscale(tpow[m], s5[m - 1], p), p)
        A4 = pscale(S3, (-5) % p, p)
        inv12 = pow(12, p - 2, p)
        A6 = pscale(padd(pscale(S3, 5, p), pscale(S5, 7, p), p),
                    (-1) % p, p)
        A6 = pscale(A6, inv12, p)
        # A6 must be integral: 12 | 5 s3(m) + 7 s5(m) for all m
        for m in range(1, min(prec, 40)):
            assert (5 * s3[m - 1] + 7 * s5[m - 1]) % 12 == 0

        g4 = _pow_series(gS, 4, p, prec)
        g6 = _pow_series(gS, 6, p, prec)
        w2 = ps_trunc(pmul(wS, wS, p), prec)
        r2 = ps_trunc(pmul(rS, rS, p), prec)
        rw = ps_trunc(pmul(rS, wS, p), prec)
        wz = ps_trunc(pmul(wS, zS, p), prec)
        za1 = ps_trunc(pmul(zS, a1, p), prec)
        wa1 = ps_trunc(pmul(wS, a1, p), prec)
        ra1 = ps_trunc(pmul(rS, a1, p), prec)
        rwa1 = ps_trunc(pmul(rw, a1, p), prec)
        ra2 = ps_trunc(pmul(rS, a2, p), prec)
        r2a2 = ps_trunc(pmul(r2, a2, p), prec)
        r3 = ps_trunc(pmul(r2, rS, p), prec)
        z2 = ps_trunc(pmul(zS, zS, p), prec)
        za3 = ps_trunc(pmul(zS, a3, p), prec)
        rza1 = ps_trunc(pmul(pmul(rS, zS, p), a1, p), prec)
        ra4 = ps_trunc(pmul(rS, a4, p), prec)
        wa3 = ps_trunc(pmul(wS, a3, p), prec)
        g4A4 = ps_trunc(pmul(g4, A4, p), prec)
        g6A6 = ps_trunc(pmul(g6, A6, p), prec)

        R1 = coef(a1, n)
        R2 = (coef(a2, n) - coef(wa1, n) - coef(w2, n)) % p
        R3 = (coef(a3, n) + coef(ra1, n)) % p
        R4 = (coef(a4, n) - coef(wa3, n) + 2 * coef(ra2, n)
              - coef(za1, n) - coef(rwa1, n) + 3 * coef(r2, n)
              - 2 * coef(wz, n) - coef(g4A4, n)) % p
        R5 = (coef(a6, n) + coef(ra4, n) + coef(r2a2, n) + coef(r3, n)
              - coef(za3, n) - coef(rza1, n) - coef(z2, n)
              - coef(g6A6, n)) % p

        # kappa_f(n): coefficient of t_n in [S^n] f(t(S)).  t_n occurs in
        # [S^n] t^m only for m = 1 (the other m-1 indices would sum to 0),
        # so kappa_f(n) = s_f(1) = 1 for f = 3, 5, and k6 = (5+7)/12 = 1.
        k3, k5 = s3[0], s5[0]
        k6 = (5 * k3 + 7 * k5) * pow(12, p - 2, p) % p

        tn = (-R5) * pow(k6, p - 2, p) % p
        zn = (R4 + 5 * k3 * tn) % p
        rn = (-R3 - 2 * zn) % p
        wn = (R2 + 3 * rn) % p
        gn = (R1 + 2 * wn) % p
        tS[n], zS[n], rS[n], wS[n], gS[n] = tn, zn, rn, wn, gn

    # verification: t_1 = -1 and the five equations vanish to order prec
    assert tS[1] % p == (-1) % p, "t_1 != -1"
    if not verify:
        return gS, wS, rS, zS, tS
    g4 = _pow_series(gS, 4, p, prec)
    g6 = _pow_series(gS, 6, p, prec)
    S3 = [0] * prec
    S5 = [0] * prec
    tpow = [[1] + [0] * (prec - 1)]
    for m in range(1, prec):
        tpow.append(ps_trunc(pmul(tpow[-1], tS, p), prec))
    for m in range(1, prec):
        if s3[m - 1]:
            S3 = padd(S3, pscale(tpow[m], s3[m - 1], p), p)
        if s5[m - 1]:
            S5 = padd(S5, pscale(tpow[m], s5[m - 1], p), p)
    A4v = pscale(S3, (-5) % p, p)
    A6v = pscale(padd(pscale(S3, 5, p), pscale(S5, 7, p), p),
                 (-1) % p, p)
    A6v = pscale(A6v, pow(12, p - 2, p), p)
    w2 = ps_trunc(pmul(wS, wS, p), prec)
    r2 = ps_trunc(pmul(rS, rS, p), prec)
    rw = ps_trunc(pmul(rS, wS, p), prec)
    r3 = ps_trunc(pmul(r2, rS, p), prec)
    z2 = ps_trunc(pmul(zS, zS, p), prec)
    wa1 = ps_trunc(pmul(wS, a1, p), prec)
    ra1 = ps_trunc(pmul(rS, a1, p), prec)
    rza1 = ps_trunc(pmul(pmul(rS, zS, p), a1, p), prec)
    ra2 = ps_trunc(pmul(rS, a2, p), prec)
    ra4 = ps_trunc(pmul(rS, a4, p), prec)
    wa3 = ps_trunc(pmul(wS, a3, p), prec)
    za3 = ps_trunc(pmul(zS, a3, p), prec)
    wz = ps_trunc(pmul(wS, zS, p), prec)
    F1 = padd(padd(a1, pscale(wS, 2, p), p), pscale(gS, (-1) % p, p), p)
    F2 = psub(padd(a2, pscale(rS, 3, p), p), wa1, p)
    F2 = psub(F2, w2, p)
    F3 = padd(padd(a3, ra1, p), pscale(zS, 2, p), p)
    F4 = padd(a4, pscale(ra2, 2, p), p)
    F4 = psub(F4, wa3, p)
    F4 = psub(F4, ps_trunc(pmul(padd(rw, zS, p), a1, p), prec), p)
    F4 = padd(F4, pscale(r2, 3, p), p)
    F4 = psub(F4, pscale(wz, 2, p), p)
    F4 = psub(F4, ps_trunc(pmul(g4, A4v, p), prec), p)
    F5 = padd(a6, ra4, p)
    F5 = padd(F5, ps_trunc(pmul(r2, a2, p), prec), p)
    F5 = padd(F5, r3, p)
    F5 = psub(F5, za3, p)
    F5 = psub(F5, rza1, p)
    F5 = psub(F5, z2, p)
    F5 = psub(F5, ps_trunc(pmul(g6, A6v, p), prec), p)
    for name, F in (("F1", F1), ("F2", F2), ("F3", F3), ("F4", F4),
                    ("F5", F5)):
        assert all(c % p == 0 for c in F[:prec]), "%s nonzero: %s" % (
            name, [c % p for c in F[:20]])
    return gS, wS, rS, zS, tS


# --------------------------------------------------------------- theta tools
def theta_series(Z, tS, p, prec):
    """Theta(Z,t) = sum_l (-1)^l t^{T_l} Z^l modulo S^prec (Z a unit)."""
    # powers of t
    tpow = [[1] + [0] * (prec - 1)]
    for m in range(1, prec):
        tpow.append(ps_trunc(pmul(tpow[-1], tS, p), prec))
    Zinv = ps_inv(Z, p, prec)
    # l range: T_l = l(l-1)/2 < prec
    L = 2
    while (L + 1) * L // 2 < prec:
        L += 1
    # L ~ sqrt(2 prec); negative l: T_{-m} = m(m+1)/2 < prec
    Mn = 1
    while (Mn + 1) * (Mn + 2) // 2 < prec:
        Mn += 1
    total = [1] + [0] * (prec - 1)     # l = 0 term: (-1)^0 t^0 Z^0 = 1
    Zl = [1] + [0] * (prec - 1)          # Z^0
    for l in range(1, L + 1):
        Zl = ps_trunc(pmul(Zl, Z, p), prec)
        Tl = l * (l - 1) // 2
        if Tl < prec:
            term = ps_trunc(pmul(tpow[Tl], Zl, p), prec)
            total = ps_trunc(padd(total, pscale(term, (-1) ** l % p, p), p),
                             prec)
    Zl = Zinv
    for m in range(1, Mn + 1):
        Tl = m * (m + 1) // 2
        if Tl < prec:
            term = ps_trunc(pmul(tpow[Tl], Zl, p), prec)
            total = ps_trunc(padd(total, pscale(term, (-1) ** m % p, p), p),
                             prec)
        Zl = ps_trunc(pmul(Zl, Zinv, p), prec)
    return total


def lambdaseries(tS, p, prec):
    """Lambda(t) = prod_{a>=1} (1-t^a)^3 modulo S^prec."""
    Lam = [1] + [0] * (prec - 1)
    ta = [1] + [0] * (prec - 1)
    for a in range(1, prec):
        ta = ps_trunc(pmul(ta, tS, p), prec)
        if all(c == 0 for c in ta):
            break
        fac = psub([1] + [0] * (prec - 1), ta, p)
        fac = pmul_t(pmul(fac, fac, p), fac, p, prec)
        Lam = ps_trunc(pmul(Lam, fac, p), prec)
    return Lam


def Jseries(Z, tS, p, prec):
    """J(Z,t) = prod_{a>=1} (1-t^a)(1-t^a Z)(1-t^a/Z) (triple product)."""
    Zinv = ps_inv(Z, p, prec)
    J = [1] + [0] * (prec - 1)
    ta = [1] + [0] * (prec - 1)
    one = [1] + [0] * (prec - 1)
    for a in range(1, prec):
        ta = ps_trunc(pmul(ta, tS, p), prec)
        if all(c == 0 for c in ta):
            break
        f1 = psub(one, ta, p)
        f2 = psub(one, pmul_t(ta, Z, p, prec), p)
        f3 = psub(one, pmul_t(ta, Zinv, p, prec), p)
        J = ps_trunc(pmul(pmul(J, f1, p), pmul(f2, f3, p), p), prec)
    return J


def Hb_series(Z, tS, b, p, prec):
    """H_b(Z,t) = (1+Z+...+Z^{b-1}) J(Z^b,t) J(Z,t)^{-1}."""
    # (1+Z+...+Z^{b-1})
    g = ps_trunc([1], prec)
    Zc = ps_trunc([1], prec)
    for _ in range(b - 1):
        Zc = ps_trunc(pmul(Zc, Z, p), prec)
        g = ps_trunc(padd(g, Zc, p), prec)
    Jb = Jseries(ps_trunc(_pow_series(Z, b, p, prec), prec), tS, p, prec)
    Jz = Jseries(Z, tS, p, prec)
    Jzi = ps_inv(Jz, p, prec)
    return ps_trunc(pmul(g, pmul(Jb, Jzi, p), p), prec)


# ------------------------------------------------------ Tate net formulas
def _Aj(v):
    V = sum(v)
    return [2 * vj * vj - vj * V for vj in v]


def _Dv(v):
    s = len(v)
    return sum(_Aj(v)) + sum(v[i] * v[j] for i in range(s)
                             for j in range(i + 1, s))


def _Tl(l):
    return l * (l - 1) // 2


def tate_Wv(v, Us, gS, lam, tS, p, prec):
    """eq:tatenet: W_v as a power series in S."""
    s = len(v)
    Aj = _Aj(v)
    Dv = _Dv(v)
    # Z_v^* = prod U_j^{v_j}
    Zv = [1] + [0] * (prec - 1)
    for j in range(s):
        Uj = Us[j]
        if v[j] >= 0:
            fac = _pow_series(Uj, v[j], p, prec)
        else:
            fac = _pow_series(ps_inv(Uj, p, prec), -v[j], p, prec)
        Zv = ps_trunc(pmul(Zv, fac, p), prec)
    # G_v^* = prod_j Theta(U_j)^{A_j} prod_{i<j} Theta(U_i U_j)^{v_i v_j}
    G = [1] + [0] * (prec - 1)
    for j in range(s):
        Th = theta_series(Us[j], tS, p, prec)
        if Aj[j] >= 0:
            G = ps_trunc(pmul(G, _pow_series(Th, Aj[j], p, prec), p), prec)
        else:
            Thi = ps_inv(Th, p, prec)
            G = ps_trunc(pmul(G, _pow_series(Thi, -Aj[j], p, prec), p), prec)
    for i in range(s):
        for j in range(i + 1, s):
            e = v[i] * v[j]
            Th = theta_series(ps_trunc(pmul(Us[i], Us[j], p), prec), tS, p, prec)
            if e >= 0:
                G = ps_trunc(pmul(G, _pow_series(Th, e, p, prec), p), prec)
            else:
                Thi = ps_inv(Th, p, prec)
                G = ps_trunc(pmul(G, _pow_series(Thi, -e, p, prec), p), prec)
    Ginv = ps_inv(G, p, prec)
    # (gamma Lambda)^{D_v - 1}
    gL = ps_trunc(pmul(gS, lam, p), prec)
    pre = _pow_series(gL, Dv - 1, p, prec)
    # prod U_j^{T_{v_j}}
    for j in range(s):
        pre = ps_trunc(pmul(pre, _pow_series(Us[j], _Tl(v[j]), p, prec), p),
                       prec)
    Th = theta_series(Zv, tS, p, prec)
    return ps_trunc(pmul(pmul(pre, Ginv, p), Th, p), prec)


def tate_Cquot(b, v, Us, gS, lam, tS, p, prec):
    """eq:tatequot: C_{b,v} as a power series in S."""
    s = len(v)
    Aj = _Aj(v)
    Dv = _Dv(v)
    bv = [b * x for x in v]
    Zv = [1] + [0] * (prec - 1)
    for j in range(s):
        if v[j] >= 0:
            fac = _pow_series(Us[j], v[j], p, prec)
        else:
            fac = _pow_series(ps_inv(Us[j], p, prec), -v[j], p, prec)
        Zv = ps_trunc(pmul(Zv, fac, p), prec)
    G = [1] + [0] * (prec - 1)
    for j in range(s):
        Th = theta_series(Us[j], tS, p, prec)
        if Aj[j] >= 0:
            G = ps_trunc(pmul(G, _pow_series(Th, Aj[j], p, prec), p), prec)
        else:
            Thi = ps_inv(Th, p, prec)
            G = ps_trunc(pmul(G, _pow_series(Thi, -Aj[j], p, prec), p), prec)
    for i in range(s):
        for j in range(i + 1, s):
            e = v[i] * v[j]
            Th = theta_series(ps_trunc(pmul(Us[i], Us[j], p), prec), tS, p, prec)
            if e >= 0:
                G = ps_trunc(pmul(G, _pow_series(Th, e, p, prec), p), prec)
            else:
                Thi = ps_inv(Th, p, prec)
                G = ps_trunc(pmul(G, _pow_series(Thi, -e, p, prec), p), prec)
    Gpow = _pow_series(G, b * b - 1, p, prec)   # (G_v^*)^{1-b^2}: invert
    Gpow = ps_inv(Gpow, p, prec)
    gL = ps_trunc(pmul(gS, lam, p), prec)
    pre = _pow_series(gL, (b * b - 1) * Dv, p, prec)
    for j in range(s):
        e = _Tl(bv[j]) - _Tl(v[j])
        if e >= 0:
            pre = ps_trunc(pmul(pre, _pow_series(Us[j], e, p, prec), p), prec)
        else:
            Ui = ps_inv(Us[j], p, prec)
            pre = ps_trunc(pmul(pre, _pow_series(Ui, -e, p, prec), p), prec)
    Hb = Hb_series(Zv, tS, b, p, prec)
    return ps_trunc(pmul(pmul(pre, Gpow, p), Hb, p), prec)


# ------------------------------------------------- branch evaluation, checks
def eval_on_branch(fam, val, p, prec, Dinv=None):
    """Evaluate a family Val (N, m) on the + branches Y_j^{+}(S),
    modulo S^prec.  Returns the power series N(branches)/D^m."""
    N, m = val
    s = fam.s
    br = branches(fam, p, prec)
    Ys = [br[j][0] for j in range(s)]      # + branch
    total = [0] * prec
    for k, coord in enumerate(N):
        if not any(coord):
            continue
        term = ps_trunc(coord, prec)
        for i in range(s):
            if (k >> i) & 1:
                term = pmul_t(term, Ys[i], p, prec)
        total = ps_trunc(padd(total, term, p), prec)
    if Dinv is None:
        Dinv = ps_inv(fam.D, p, prec)
    Dm = _pow_series(Dinv, m, p, prec)
    return ps_trunc(pmul(total, Dm, p), prec)


def tate_Y(U, tS, p, prec):
    """Y(U,t) = U^2/(1-U)^3 + sum_{a,k>=1} t^{ak}
    (C(k,2) U^k - C(k+1,2) U^{-k} + k), modulo S^prec."""
    Uinv = ps_inv(U, p, prec)
    one = [1] + [0] * (prec - 1)
    # U^2/(1-U)^3
    Um = pmul_t(U, U, p, prec)
    d = psub(one, U, p)
    d3 = pmul_t(pmul(d, d, p), d, p, prec)
    Y = pmul_t(Um, ps_inv(d3, p, prec), p, prec)
    # sum over a,k
    Upos = [U]                       # U^k
    Uneg = [Uinv]                    # U^{-k}
    Kmax = max(2, prec)
    for k in range(2, Kmax + 1):
        Upos.append(ps_trunc(pmul(Upos[-1], U, p), prec))
        Uneg.append(ps_trunc(pmul(Uneg[-1], Uinv, p), prec))
    ta = [[1] + [0] * (prec - 1)]
    for m in range(1, prec):
        ta.append(ps_trunc(pmul(ta[-1], tS, p), prec))
    # eq:tatey, coefficientwise: t^{ak} (C(k,2) U^k - C(k+1,2) U^{-k} + k)
    for a in range(1, prec):
        if a >= len(ta) or all(c == 0 for c in ta[a]):
            break
        for k in range(1, (prec - 1) // a + 1):
            tm = ta[a * k]
            if all(c == 0 for c in tm):
                continue
            c1 = k * (k - 1) // 2
            c2 = (k + 1) * k // 2
            t1 = pmul_t(tm, Upos[k - 1], p, prec)
            t2 = pmul_t(tm, Uneg[k - 1], p, prec)
            t3 = tm
            term = ps_trunc(padd(pscale(t1, c1, p),
                                 pscale(t2, (-c2) % p, p), p), prec)
            term = ps_trunc(padd(term, pscale(t3, k, p), p), prec)
            Y = ps_trunc(padd(Y, term, p), prec)
    return Y


def tate_X(U, tS, p, prec):
    """X(U,t) = U/(1-U)^2 + sum_{a,k>=1} k t^{ak}(U^k+U^{-k}-2)."""
    Uinv = ps_inv(U, p, prec)
    one = [1] + [0] * (prec - 1)
    d = psub(one, U, p)
    d2 = ps_trunc(pmul(d, d, p), prec)
    X = pmul_t(U, ps_inv(d2, p, prec), p, prec)
    Upow = [U]
    Uneg = [Uinv]
    for k in range(2, prec + 1):
        Upow.append(ps_trunc(pmul(Upow[-1], U, p), prec))
        Uneg.append(ps_trunc(pmul(Uneg[-1], Uinv, p), prec))
    ta = [[1] + [0] * (prec - 1)]
    for a in range(1, prec):
        ta.append(ps_trunc(pmul(ta[-1], tS, p), prec))
    two = [2] + [0] * (prec - 1)
    for a in range(1, prec):
        if a >= len(ta) or all(c == 0 for c in ta[a]):
            break
        for k in range(1, (prec - 1) // a + 1):
            tm = ta[a * k]
            if all(c == 0 for c in tm):
                continue
            term = ps_trunc(padd(Upow[k - 1], Uneg[k - 1], p), prec)
            term = psub(term, two, p)
            X = ps_trunc(padd(X, pmul_t(tm, pscale(term, k % p, p), p,
                                        prec), p), prec)
    return X


def branch_seed(fam, p, prec=12):
    """Pick U_j(0) in {u_j, u_j^{-1}} so the Tate branch matches the
    family's + Hensel y branch.  At S=0 the coordinate change
    y = gamma^3 Y + w gamma^2 X + z reduces to y = Y(U,t) (gamma(0)=1,
    w(0)=0, z(0)=0), and X(U,0) = U/(1-U)^2 is invariant under U -> 1/U,
    so both seeds solve the x equation; the ordinate selects the branch:
    the correct seed is the one with Y(seed, 0) = Yp_j(0).  For the toy
    the signs are NOT uniform: Yp picks sqrt(E_0)=+6, sqrt(E_1)=+22,
    giving seeds (1/u_0, u_1) = (24, 3)."""
    br = branches(fam, p, prec)
    tS = [0] * prec
    seeds = []
    for j in range(fam.s):
        Yp0 = br[j][0][0] % p
        found = None
        for cand in (fam.u[j] % p, pow(fam.u[j] % p, p - 2, p)):
            U = [cand] + [0] * (prec - 1)
            if tate_Y(U, tS, p, prec)[0] % p == Yp0:
                assert found is None, "both seeds match Yp_%d(0)" % j
                found = cand
        assert found is not None, "no seed matches Yp_%d(0)" % j
        seeds.append(found)
    return seeds


def run_tate_checks(fam, p, prec=96, tests=None, verbose=True):
    """Solve the Tate recursion and U_j, then compare eq:tatenet and
    eq:tatequot against the family net on the + branch."""
    if tests is None:
        tests = [("W", (1, 0)), ("W", (0, 1)), ("W", (1, 1)),
                 ("W", (2, 0)), ("W", (1, -1)),
                 ("C", (3, (1, 0))), ("C", (3, (1, 1))),
                 ("C", (9, (1, 0))), ("C", (27, (1, 1)))]
    gS, wS, rS, zS, tS = tate_recursion(fam, p, prec)
    seeds = branch_seed(fam, p)
    Us = [solve_U(fam._xjs[j], gS, rS, tS, seeds[j], p, prec)
          for j in range(fam.s)]
    # residual check: x_j(S) = gamma^2 X(U_j, t) + r identically
    g2 = ps_trunc(pmul(gS, gS, p), prec)
    for j in range(fam.s):
        X = tate_X(Us[j], tS, p, prec)
        resid = ps_trunc(psub(padd(pmul_t(g2, X, p, prec), rS, p),
                               fam._xjs[j], p), prec)
        assert all(c % p == 0 for c in resid), \
            "U_%d residual: %s" % (j, [c % p for c in resid[:10]])
        assert Us[j][0] % p == seeds[j], "U_%d(0) != branch seed" % j
    # ordinate check: y_j(S) = gamma^3 Y(U_j,t) + w gamma^2 X(U_j,t) + z
    # identically on the + Hensel branch (tate.tex line 62, line 79)
    g3 = ps_trunc(pmul(g2, gS, p), prec)
    gw = ps_trunc(pmul(g2, wS, p), prec)
    br = branches(fam, p, prec)
    for j in range(fam.s):
        yT = ps_trunc(padd(pmul(g3, tate_Y(Us[j], tS, p, prec), p),
                           pmul_t(gw, tate_X(Us[j], tS, p, prec), p, prec),
                           p), prec)
        yT = ps_trunc(padd(yT, zS, p), prec)
        Yp = br[j][0]
        bad = next((i for i in range(prec) if (yT[i] - Yp[i]) % p), None)
        assert bad is None, "ordinate j=%d mismatch at S^%d: %d != %d" % (
            j, bad, yT[bad] % p, Yp[bad] % p)
    lam = lambdaseries(tS, p, prec)
    Dinv = ps_inv(fam.D, p, prec)
    report = {"prec": prec, "checks": []}
    for kind, arg in tests:
        if kind == "W":
            v = arg
            lhs = eval_on_branch(fam, fam.w(v), p, prec, Dinv)
            rhs = tate_Wv(v, Us, gS, lam, tS, p, prec)
        else:
            b, v = arg
            lhs = eval_on_branch(fam, fam.c_quot(b, v), p, prec, Dinv)
            rhs = tate_Cquot(b, v, Us, gS, lam, tS, p, prec)
        bad = None
        for i in range(prec):
            li = lhs[i] if i < len(lhs) else 0
            ri = rhs[i] if i < len(rhs) else 0
            if (li - ri) % p:
                bad = (i, li, ri)
                break
        ok = bad is None
        report["checks"].append({"kind": kind, "arg": str(arg), "ok": ok,
                                 "first_bad": bad})
        if verbose:
            print("%-4s v=%-12s %s%s" % (kind, arg, "OK" if ok else "FAIL",
                                         "" if ok else " at S^%d: %d != %d"
                                         % bad), flush=True)
    return report


def solve_U(xjS, gS, rS, tS, u0, p, prec):
    """Solve x_j(S) = gamma^2 X(U,t) + r for U(S), U(0) = u0, by Newton
    iteration in k[[S]] modulo S^prec.  X is eq:tatex:

        X(U,t) = U/(1-U)^2 + sum_{a,k>=1} k t^{ak}(U^k+U^{-k}-2),

    with dX/dU = 1/(1-U)^2 + 2U/(1-U)^3
               + sum_{a,k>=1} k^2 t^{ak}(U^{k-1}-U^{-k-1})."""
    tSm = ps_trunc(tS, prec)

    def X_and_dX(U, m):
        Uinv = ps_inv(U, p, m)
        one = [1] + [0] * (m - 1)
        d = psub(one, U, p)
        dinv = ps_inv(d, p, m)
        d2 = ps_trunc(pmul(dinv, dinv, p), m)
        d3 = ps_trunc(pmul(d2, dinv, p), m)
        X = pmul_t(U, d2, p, m)
        dX = ps_trunc(padd(d2, pmul_t(pscale(U, 2, p), d3, p, m), p), m)
        Upow = [U]
        Uneg = [Uinv]
        Ukm1 = [one]
        for k in range(2, m + 1):
            Upow.append(ps_trunc(pmul(Upow[-1], U, p), m))
            Uneg.append(ps_trunc(pmul(Uneg[-1], Uinv, p), m))
            Ukm1.append(Upow[-2])
        tpow = [[1] + [0] * (m - 1)]
        for a in range(1, m):
            tpow.append(ps_trunc(pmul(tpow[-1], tSm, p), m))
        two = [2] + [0] * (m - 1)
        for a in range(1, m):
            for k in range(1, (m - 1) // a + 1):
                ta = tpow[a * k]
                if all(c == 0 for c in ta):
                    continue
                kmod = k % p
                # X += k t^{ak} (U^k + U^{-k} - 2)
                term = ps_trunc(padd(Upow[k - 1], Uneg[k - 1], p), m)
                term = psub(term, two, p)
                term = pscale(term, kmod, p)
                X = ps_trunc(padd(X, pmul_t(ta, term, p, m), p), m)
                # dX += k^2 t^{ak} (U^{k-1} - U^{-k-1})
                term2 = psub(Ukm1[k - 1], Uneg[k], p)
                term2 = pscale(term2, kmod * kmod % p, p)
                dX = ps_trunc(padd(dX, pmul_t(ta, term2, p, m), p), m)
        return ps_trunc(X, m), ps_trunc(dX, m)

    U = [u0 % p] + [0] * (prec - 1)
    g2 = ps_trunc(pmul(gS, gS, p), prec)
    cur = 1
    while cur < prec:
        m = min(2 * cur, prec)
        Utr = ps_trunc(U, m)
        X, dX = X_and_dX(Utr, m)
        F = ps_trunc(padd(pmul_t(g2, X, p, m), rS, p), m)
        F = ps_trunc(psub(F, xjS, p), m)
        dFdU = ps_trunc(pmul_t(g2, dX, p, m), m)
        corr = ps_trunc(pmul_t(F, ps_inv(dFdU, p, m), p, m), m)
        U = ps_trunc(psub(U, corr, p), prec)
        cur = m
    return U