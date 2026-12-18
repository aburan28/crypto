#!/usr/bin/env python3
"""Stage (c): Tate branch machinery (tate.tex, eq. (5.branch)).

The cleared family sum is a polynomial

    G(S) = D(S)^{e_0} * Sigma(S) = D(S)^{e_0 - m} * (n_0 + n_1 y_0
           + n_2 y_1 + n_3 y_0 y_1),

linear in the ordinate variables Y_i on the free basis of
A = F_p[S][Y_0,Y_1]/(Y_0^2+L_0Y_0-N_0, Y_1^2+L_1Y_1-N_1).

The branches of the j-th quadratic at S=0 are

    Y_j^{+-}(S) = (-L_j +- Z_j)/2,   Z_j^2 = E_j = L_j^2 + 4 N_j,

honest formal power series because E_j(0) = xi_j^2 (1 + 4 xi_j) is a
nonzero square in F_p for admissible u_j (here 36 = 6^2 and 14 = 22^2
for the toy with u = (2,3)); their difference Z_j is a unit.

Two-point Lagrange interpolation in each ordinate gives, for ANY element
T of A tensor F_p((S)) -- this is a formal identity, not an accident:

    T = sum_eps T_eps * prod_i l_i^{eps_i}(Y_i),
    l_i^{+} = (Y_i - Y_i^-)/(Y_i^+ - Y_i^-),
    l_i^{-} = (Y_i - Y_i^+)/(Y_i^- - Y_i^+),
    T_eps = T evaluated at (Y_0^{eps_0}, Y_1^{eps_1}),

because evaluation at two distinct nodes is injective on the rank-2
algebra in each variable (Vandermonde), and A is a tensor product of
two such algebras.  In the paper's notation T = G/D^{e_0} with the
external factor pulled out:

    G = sum_eps W_eps H_eps,
    W_eps = D^{e_0} prod_i (y_i - Y_i^{-eps_i}) / (Y_i^{eps_i} - Y_i^{-eps_i}),
    H_eps = (uncleared sum) evaluated on the branch.

Since both sides carry the unit factor D^{e_0 - m}, the identity reduces
coefficientwise (mod S^prec, any prec -- the identity is in F_p[[S]]):

    n_0 + n_1 y_0 + n_2 y_1 + n_3 y_0 y_1
      = sum_eps [ prod_i (y_i - Y_i^{-eps_i}) / (Y_i^{eps_i} - Y_i^{-eps_i}) ]
                * N_eps(S),

where N_eps is the numerator coordinate combination evaluated on the
branch power series.  We verify this coefficientwise modulo S^prec with
prec configurable; the identity is a theorem, so the numerical check
validates the branch computation and the formula wiring, not a new fact.

Note: the branch series need NOT converge at S=1 in the 47-adic sense
(the roots of E_j all have valuation 0), so "Y_j^+(1) = y_j" is a
statement about specialization of the algebraic function, not series
evaluation; we do not check it as a power-series identity.
"""

from itertools import product

from s5core import padd, psub, pmul, pscale
from family import Family


def ps_trunc(A, n):
    return list(A[:n])


def pmul_t(A, B, p, n):
    if n <= 0:
        return []
    return pmul(A, B, p)[:n]


def ps_inv(A, p, prec):
    """Inverse of a power series modulo S^prec; requires A[0] != 0."""
    a0 = A[0] % p
    assert a0 != 0, "non-unit constant term"
    a0i = pow(a0, p - 2, p)
    R = [0] * prec
    R[0] = a0i
    for n in range(1, prec):
        s = 0
        hi = min(n, len(A) - 1)
        for k in range(1, hi + 1):
            s = (s + A[k] * R[n - k]) % p
        R[n] = (-s) * a0i % p
    return R


def hensel_sqrt(E, p, prec):
    """Z modulo S^prec with Z^2 = E; requires E[0] != 0 and E[0] a square."""
    assert len(E) >= 1 and E[0] % p != 0, "Z(0) must be a nonzero square"
    z0 = None
    for x in range(p):
        if x * x % p == E[0] % p:
            z0 = x
            break
    assert z0 is not None, "E(0) is not a square in F_p"
    Z = [0] * prec
    Z[0] = z0
    k = 1
    while k < prec:
        m = min(2 * k, prec)
        Etr = ps_trunc(E, m)
        Z2 = pmul_t(Z, Z, p, m)
        diff = ps_trunc(padd(Etr, pscale(Z2, (-1) % p, p), p), m)
        twoZ = ps_trunc(pscale(Z, 2, p), m)
        inv2Z = ps_inv(twoZ, p, m)
        corr = pmul_t(diff, inv2Z, p, m)
        Z = ps_trunc(padd(Z, corr, p), prec)
        k = m
    return Z[:prec]


def branches(fam, p, prec):
    """The two branches per ordinate, truncated to prec: (Yp, Ym, Z)."""
    inv2 = pow(2, p - 2, p)
    out = []
    for j in range(fam.s):
        Zj = hensel_sqrt(fam.E[j], p, prec)
        Lj = ps_trunc(fam.L[j], prec)
        Yp = ps_trunc(pscale(padd(pscale(Lj, (-1) % p, p), Zj, p), inv2, p), prec)
        Ym = ps_trunc(pscale(psub(pscale(Lj, (-1) % p, p), Zj, p), inv2, p), prec)
        assert Zj[0] % p != 0, "branch difference is not a unit"
        out.append((Yp, Ym, Zj))
    return out


def branch_interp_check(fam, Sigma, prec=256):
    """Verify the eq. (5.branch) interpolation identity for the family
    sum Sigma = (N, m), modulo S^prec.  The identity is checked per
    coordinate on the free basis of A (the projection Y_i -> y_i turns
    it into the paper's G = sum_eps W_eps H_eps).  Returns a report
    dict; raises AssertionError on failure."""
    p = fam.p
    s = fam.s
    N, m = Sigma

    # ---- branch power series
    br = branches(fam, p, prec)

    # For each eps: Lagrange factors l_i^{eps_i} = a_i + b_i Y_i with
    # b_i = 1/(Y^eps - Y^{-eps}), a_i = -Y^{-eps}/(Y^eps - Y^{-eps});
    # the basis coordinate k (bitmask over ordinates) of the product is
    # prod_{i in k} b_i * prod_{i not in k} a_i.
    rhs = [[0] * prec for _ in range(1 << s)]
    for eps in product((0, 1), repeat=s):
        # T_eps = numerator evaluated on the branch monomials
        Teps = ps_trunc([0], prec)
        for k, coord in enumerate(N):
            if not any(coord):
                continue
            term = ps_trunc(coord, prec)
            for i in range(s):
                if (k >> i) & 1:
                    # eps=1 evaluates the + branch Yp, eps=0 the - branch
                    Yi = br[i][0] if eps[i] else br[i][1]
                    term = pmul_t(term, Yi, p, prec)
            Teps = ps_trunc(padd(Teps, term, p), prec)
        # coefficients a_i, b_i of the Lagrange factors
        ab = []
        for i in range(s):
            Yp, Ym, _ = br[i]
            Yin = Ym if eps[i] else Yp              # Y_i^{-eps_i}
            diff = (psub(Yp, Ym, p) if eps[i]
                    else psub(Ym, Yp, p))           # Y^eps - Y^{-eps}
            invdiff = ps_inv(diff, p, prec)
            bi = invdiff
            ai = pmul_t(pscale(Yin, (-1) % p, p), invdiff, p, prec)
            ab.append((ai, bi))
        # accumulate rhs_k += T_eps * coeff_k
        for k in range(1 << s):
            coeff = ps_trunc([1], prec)
            for i in range(s):
                ai, bi = ab[i]
                f = bi if (k >> i) & 1 else ai
                coeff = pmul_t(coeff, f, p, prec)
            rhs[k] = ps_trunc(padd(rhs[k], pmul_t(Teps, coeff, p, prec), p),
                              prec)

    bad = None
    for k in range(1 << s):
        lhs = ps_trunc(N[k], prec)
        for t in range(prec):
            lk = lhs[t] if t < len(lhs) else 0
            rk = rhs[k][t]
            if (lk - rk) % p:
                bad = (k, t)
                break
        if bad:
            break
    if bad is not None:
        k, t = bad
        raise AssertionError(
            "interpolation identity fails: coord %d at S^%d: lhs=%d rhs=%d"
            % (k, t, N[k][t] if t < len(N[k]) else 0, rhs[k][t]))

    return {"m": m, "prec": prec, "interpolation_ok": True}