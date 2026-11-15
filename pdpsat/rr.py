"""Riemann-Roch / Abel decomposition: R = P_1 + ... + P_m through the space L((m+1) O).

On E: y^2 = x^3 + a x + b a set of n points (with multiplicity) sums to O iff it is the zero
set of some f in L(n O) = span{x^i y^e : 2 i + 3 e <= n, e in {0, 1}} (dimension n for n >= 2).
So R = sum s_i P_i with m points iff -R, s_1 P_1, ..., s_m P_m are the zeros of one
f = A(x) + y B(x) in L((m+1) O). Fixing -R and k points leaves a linear space W of dimension
m - k; the abscissas of the remaining zeros of f in W are the roots of the residual
polynomial N_f(x) / prod(x - x_known), N_f = A^2 - (x^3 + a x + b) B^2, whose coefficients are
quadratic in the parameters of f.

Decomposer (sorted, signed subsets in the order of attack.enum_decomposer):
- depth m - 2 prefix: W is a pencil span(g0, g1) (fraction-free elimination, no inversion);
- mode "enum": for each signed point P_{m-1} = s fb[j], f = g1(P) g0 - g0(P) g1 is the unique
  function of the pencil through P, and the last abscissa is read off the top two
  coefficients of N_f: x_m = -c_{n-1}/c_n - (x_R + sum of known x). One inversion per leaf,
  the same as the baseline's one addition per leaf (this is case m - k = 1).
- mode "tscan": normalise the pencil to f = h0 + t h1 with lead(h0) = 1, lead(h1) = 0, so
  the residual is the monic quadratic x^2 - e1(t) x + e2(t), e1, e2 of degree <= 2 in t; scan
  every t in F_p and test whether both roots are factor-base abscissas (reference, costs p).
- mode "lattice": small values of (e1, e2) by LLL; see `lattice_try`.

Cost accounting. The decomposer performs no curve additions. Its field work is counted
(inversions I, multiplications M) and converted to affine-addition equivalents with the
usual model addition = I + 3M and I = 10 M: add_eq = (10 I + M) / 13. Registered in
rhogap.DECOMPOSERS, the decomposer adds these equivalents to the CountingCurve's counter, so
the harness's "adds" = real curve additions (targets) + field work in addition units.
"""

from __future__ import annotations

from itertools import combinations, product

from .ecc import Curve, Point, sqrt_mod

INV_WEIGHT = 10  # I = 10 M
ADD_COST = INV_WEIGHT + 3  # one affine addition = I + 3 M, in M


# ---------------------------------------------------------------------------
# The Riemann-Roch space L(n O) and norms
# ---------------------------------------------------------------------------

def rr_basis(n: int) -> list[tuple[int, int]]:
    """Monomials x^i y^e (as (i, e)) with pole order 2 i + 3 e <= n, ordered by pole order."""
    mons = [(i, 0) for i in range(n // 2 + 1)] + [(i, 1) for i in range((n - 3) // 2 + 1) if n >= 3]
    return sorted(mons, key=lambda t: 2 * t[0] + 3 * t[1])


def mon_values(E: Curve, basis, P) -> list[int]:
    x, y = P
    p = E.p
    return [pow(x, i, p) * (y if e else 1) % p for i, e in basis]


def split_AB(basis, f) -> tuple[list[int], list[int]]:
    """f = A(x) + y B(x) as coefficient lists (low degree first)."""
    da = max(i for i, e in basis if e == 0)
    db = max((i for i, e in basis if e == 1), default=-1)
    A, B = [0] * (da + 1), [0] * (db + 1)
    for (i, e), c in zip(basis, f):
        (B if e else A)[i] = c
    return A, B


def pmul(P, Q, p):
    if not P or not Q:
        return []
    out = [0] * (len(P) + len(Q) - 1)
    for i, a in enumerate(P):
        if a:
            for j, b in enumerate(Q):
                out[i + j] = (out[i + j] + a * b) % p
    return out


def padd(P, Q, p, s=1):
    out = [0] * max(len(P), len(Q))
    for i, a in enumerate(P):
        out[i] = a
    for i, b in enumerate(Q):
        out[i] = (out[i] + s * b) % p
    return out


def norm_bilinear(E: Curve, basis, f, g, n: int) -> list[int]:
    """Coefficients (degree 0..n) of A_f A_g - (x^3 + a x + b) B_f B_g; with f = g this is N_f."""
    p = E.p
    Af, Bf = split_AB(basis, f)
    Ag, Bg = split_AB(basis, g)
    cub = [E.b, E.a, 0, 1]
    out = padd(pmul(Af, Ag, p), pmul(cub, pmul(Bf, Bg, p), p), p, -1)
    out += [0] * (n + 1 - len(out))
    return out[: n + 1]


def poly_roots_bruteforce(c: list[int], p: int) -> list[int]:
    return [x for x in range(p) if sum(ci * pow(x, i, p) for i, ci in enumerate(c)) % p == 0]


def eval_f(E: Curve, basis, f, P) -> int:
    return sum(c * v for c, v in zip(f, mon_values(E, basis, P))) % E.p


def zero_with_abscissa(E: Curve, basis, f, x: int):
    """The point Z = (x, y) on E with f(Z) = 0 (None if neither or both signs vanish)."""
    P = E.lift_x(x)
    if P is None:
        return None
    z1, z2 = eval_f(E, basis, f, P) == 0, eval_f(E, basis, f, E.neg(P)) == 0
    if z1 and not z2:
        return P
    if z2 and not z1:
        return E.neg(P)
    return None


# ---------------------------------------------------------------------------
# Linear conditions (fraction-free, no inversions)
# ---------------------------------------------------------------------------

class Ops:
    def __init__(self):
        self.inv = 0
        self.mul = 0

    def add_eq(self) -> float:
        return (INV_WEIGHT * self.inv + self.mul) / ADD_COST


def impose(Wb: list[list[int]], mv_even: list[int], mv_odd: list[int], sign: int, p: int, ops: Ops):
    """Basis of {f in span(Wb) : f(P) = 0}, P given by its monomial values split into the
    y-free part and the y part (sign = -1 evaluates at -P). None if P imposes no condition."""
    vals = [(sum(c * v for c, v in zip(w, mv_even)) + sign * sum(c * v for c, v in zip(w, mv_odd))) % p for w in Wb]
    n = len(mv_even)
    ops.mul += len(Wb) * n
    piv = next((i for i, v in enumerate(vals) if v), None)
    if piv is None:
        return None
    vp, wp = vals[piv], Wb[piv]
    out = []
    for i, w in enumerate(Wb):
        if i == piv:
            continue
        vi = vals[i]
        out.append([(vp * a - vi * b) % p for a, b in zip(w, wp)])
    ops.mul += 2 * (len(Wb) - 1) * n
    return out


def tangent_vec(E: Curve, basis, P) -> list[int]:
    """Row d with d . f = 0 iff f (already vanishing at P) vanishes to order 2 at P:
    the derivative along E, 2 y f_x + (3 x^2 + a) f_y (P not 2-torsion)."""
    x, y = P
    p = E.p
    out = []
    for i, e in basis:
        fx = i * pow(x, i - 1, p) * (y if e else 1) if i else 0
        fy = pow(x, i, p) if e else 0
        out.append((2 * y * fx + (3 * x * x + E.a) * fy) % p)
    return out


def impose_vec(Wb: list[list[int]], vec: list[int], p: int, ops: Ops):
    return impose(Wb, vec, [0] * len(vec), 1, p, ops)


class RRSpace:
    """Precomputed data for L((m+1) O) over a factor base."""

    def __init__(self, E: Curve, fb: list[Point], m: int):
        self.E, self.fb, self.m, self.n = E, fb, m, m + 1
        self.basis = rr_basis(self.n)
        assert len(self.basis) == self.n
        self.odd = [e for _, e in self.basis]
        self.x2i = {P[0]: i for i, P in enumerate(fb)}
        # monomial values of each factor-base point, split into y-free / y parts (free: depends on fb only)
        self.mv = []
        for P in fb:
            v = mon_values(E, self.basis, P)
            self.mv.append(([0 if o else c for c, o in zip(v, self.odd)], [c if o else 0 for c, o in zip(v, self.odd)]))
        # index of the leading monomial (largest pole order n)
        self.lead = max(range(self.n), key=lambda i: 2 * self.basis[i][0] + 3 * self.basis[i][1])

    def point_mv(self, P):
        v = mon_values(self.E, self.basis, P)
        return [0 if o else c for c, o in zip(v, self.odd)], [c if o else 0 for c, o in zip(v, self.odd)]

    def initial(self, R: Point, ops: Ops):
        """Basis of the functions in L(n O) vanishing at -R."""
        ev, od = self.point_mv(R)
        ops.mul += 2 * self.n
        I = [[int(i == j) for j in range(self.n)] for i in range(self.n)]
        return impose(I, ev, od, -1, self.E.p, ops)


# ---------------------------------------------------------------------------
# The decomposer
# ---------------------------------------------------------------------------

def _pencil_top(S: RRSpace, g0, g1, ops: Ops, ncoef: int):
    """Top `ncoef` coefficients (c_n, c_{n-1}, ...) of the three quadratic-form pieces
    P00 = N(g0), P01 = <g0, g1>, P11 = N(g1)."""
    E, n = S.E, S.n
    out = []
    for f, g in ((g0, g0), (g0, g1), (g1, g1)):
        c = norm_bilinear(E, S.basis, f, g, n)
        out.append([c[n - d] for d in range(ncoef)])
    ops.mul += 3 * n * n  # polynomial products, generously
    return out


def rr_decomposer(E: Curve, fb: list[Point], m: int, k: int | None = None, mode: str = "enum",
                  ops: Ops | None = None, find_all: bool = False, stats: dict | None = None,
                  lattice_variant: str = "uv"):
    """R -> (xs, signs) or None (or, with find_all, the set of all sorted signed decompositions
    as tuples of (j, s)). k is the number of factor-base points fixed before the last step:
    mode "enum" covers k = m - 1 (and k = m - 2 with the pencil scanned over the factor base,
    which is the same computation); "tscan" and "lattice" are k = m - 2."""
    if m < 2:
        raise ValueError("m >= 2")
    S = RRSpace(E, fb, m)
    p, n, F = E.p, S.n, len(fb)
    ops = ops if ops is not None else Ops()
    stats = stats if stats is not None else {}
    stats.setdefault("degenerate", 0)
    depth_pencil = m - 2
    sq = None
    negR = None

    def leaves_enum(R, Wb, chosen, sumx, hits):
        g0, g1 = Wb
        (a00, b00), (a01, b01), (a11, b11) = [(t[0], t[1]) for t in _pencil_top(S, g0, g1, ops, 2)]
        start = chosen[-1][0] + 1 if chosen else 0
        for j in range(start, F - 1):
            ev, od = S.mv[j]
            e0 = sum(c * v for c, v in zip(g0, ev)) % p
            o0 = sum(c * v for c, v in zip(g0, od)) % p
            e1 = sum(c * v for c, v in zip(g1, ev)) % p
            o1 = sum(c * v for c, v in zip(g1, od)) % p
            ops.mul += 2 * n
            xj = fb[j][0]
            for s in (1, -1):
                mu = (e1 + s * o1) % p        # g1(P)
                la = -(e0 + s * o0) % p       # -g0(P)
                if mu == 0 and la == 0:
                    if xj == negR[0] and (fb[j] if s == 1 else E.neg(fb[j])) == negR:
                        tv = tangent_vec(E, S.basis, negR)  # P = -R: double zero there
                        mu = sum(c * v for c, v in zip(g1, tv)) % p
                        la = -sum(c * v for c, v in zip(g0, tv)) % p
                        ops.mul += 2 * n
                    if mu == 0 and la == 0:
                        stats["degenerate"] += 1
                        continue
                mm, ml, ll = mu * mu % p, mu * la % p, la * la % p
                cn = (mm * a00 + 2 * ml * a01 + ll * a11) % p
                cn1 = (mm * b00 + 2 * ml * b01 + ll * b11) % p
                ops.mul += 9
                if cn == 0:
                    continue  # f has a zero at O: not m finite points
                ops.inv += 1
                ops.mul += 1
                xl = (-cn1 * pow(cn, -1, p) - sumx - xj) % p
                jl = S.x2i.get(xl)
                if jl is None or jl <= j:
                    continue
                f = [(mu * a + la * b) % p for a, b in zip(g0, g1)]
                Z = zero_with_abscissa(E, S.basis, f, xl)
                if Z is None:
                    stats["degenerate"] += 1
                    continue
                dec = tuple(chosen) + ((j, s), (jl, 1 if Z == fb[jl] else -1))
                hits.append(dec)
                if not find_all:
                    return True
        return False

    def normalise(Wb):
        g0, g1 = Wb
        l0, l1 = g0[S.lead], g1[S.lead]
        if l0 == 0 and l1 == 0:
            return None
        h1 = [(l1 * a - l0 * b) % p for a, b in zip(g0, g1)]
        if l0:
            inv = pow(l0, -1, p)
            h0 = [a * inv % p for a in g0]
        else:
            inv = pow(l1, -1, p)
            h0 = [b * inv % p for b in g1]
        ops.inv += 1
        ops.mul += 3 * n
        return h0, h1

    def residual_e(R, Wb, chosen):
        """(h0, h1, alpha, beta): e1(t) = sum alpha_i t^i, e2(t) = sum beta_i t^i."""
        hb = normalise(Wb)
        if hb is None:
            return None
        h0, h1 = hb
        P00, P01, P11 = _pencil_top(S, h0, h1, ops, 3)
        cn = P00[0]  # = +-1
        if cn == 0:
            return None
        icn = pow(cn, -1, p)
        known = [R[0]] + [fb[j][0] for j, _ in chosen]
        s1 = sum(known) % p
        s2 = sum(a * b for a, b in combinations(known, 2)) % p
        # sum of all roots = -c_{n-1}/c_n ; e2 total = c_{n-2}/c_n
        c1 = [P00[1], 2 * P01[1] % p, P11[1]]
        c2 = [P00[2], 2 * P01[2] % p, P11[2]]
        alpha = [(-c * icn) % p for c in c1]
        alpha[0] = (alpha[0] - s1) % p
        beta = [(c * icn - s1 * a) % p for c, a in zip(c2, alpha)]
        beta[0] = (beta[0] - s2) % p
        ops.inv += 1
        ops.mul += 12
        return h0, h1, alpha, beta

    def accept_pair(R, h0, h1, t, x1, x2, chosen, hits):
        last = chosen[-1][0] if chosen else -1
        j1, j2 = S.x2i.get(x1), S.x2i.get(x2)
        if j1 is None or j2 is None or j1 == j2 or min(j1, j2) <= last:
            return False
        f = [(a + t * b) % p for a, b in zip(h0, h1)]
        Z1, Z2 = zero_with_abscissa(E, S.basis, f, x1), zero_with_abscissa(E, S.basis, f, x2)
        if Z1 is None or Z2 is None:
            stats["degenerate"] += 1
            return False
        pts = sorted([(j1, 1 if Z1 == fb[j1] else -1), (j2, 1 if Z2 == fb[j2] else -1)])
        hits.append(tuple(chosen) + tuple(pts))
        return True

    def leaves_tscan(R, Wb, chosen, hits):
        nonlocal sq
        r = residual_e(R, Wb, chosen)
        if r is None:
            stats["degenerate"] += 1
            return False
        h0, h1, al, be = r
        if sq is None:
            sq = {}
            for z in range(p):
                sq.setdefault(z * z % p, z)
        inv2 = (p + 1) // 2
        for t in range(p):
            e1 = (al[0] + t * (al[1] + t * al[2])) % p
            e2 = (be[0] + t * (be[1] + t * be[2])) % p
            ops.mul += 6
            d = (e1 * e1 - 4 * e2) % p
            s = sq.get(d)
            if s is None:
                continue
            x1, x2 = (e1 + s) * inv2 % p, (e1 - s) * inv2 % p
            if accept_pair(R, h0, h1, t, x1, x2, chosen, hits) and not find_all:
                return True
        return False

    def leaves_lattice(R, Wb, chosen, hits):
        r = residual_e(R, Wb, chosen)
        if r is None:
            stats["degenerate"] += 1
            return False
        h0, h1, al, be = r
        ell_bits = max(fb[-1][0], 1).bit_length()
        stats["lattice_calls"] = stats.get("lattice_calls", 0) + 1
        for t, x1, x2 in lattice_try(p, al, be, ell_bits, variant=lattice_variant):
            if accept_pair(R, h0, h1, t, x1, x2, chosen, hits):
                stats["lattice_found"] = stats.get("lattice_found", 0) + 1
                if not find_all:
                    return True
        return False

    def decompose(R: Point):
        nonlocal negR
        negR = E.neg(R)
        hits: list = []
        W0 = S.initial(R, ops)
        if W0 is None:
            return set() if find_all else None

        def rec(depth, start, Wb, chosen, sumx):
            if depth == depth_pencil:
                if len(Wb) != 2:
                    stats["degenerate"] += 1
                    return False
                if mode == "enum":
                    return leaves_enum(R, Wb, chosen, sumx, hits)
                if mode == "tscan":
                    return leaves_tscan(R, Wb, chosen, hits)
                if mode == "lattice":
                    return leaves_lattice(R, Wb, chosen, hits)
                raise ValueError(mode)
            for j in range(start, F - (m - depth) + 1):
                ev, od = S.mv[j]
                for s in (1, -1):
                    if fb[j][0] == R[0] and (fb[j] if s == 1 else E.neg(fb[j])) == negR:
                        W2 = impose_vec(Wb, tangent_vec(E, S.basis, negR), p, ops)  # double zero at -R
                    else:
                        W2 = impose(Wb, ev, od, s, p, ops)
                    if W2 is None:
                        stats["degenerate"] += 1
                        continue
                    if rec(depth + 1, j + 1, W2, chosen + [(j, s)], (sumx + fb[j][0]) % p) and not find_all:
                        return True
            return False

        rec(0, 0, W0, [], R[0])
        if find_all:
            return set(hits)
        if hits:
            js = hits[0]
            return tuple(fb[j][0] for j, _ in js), tuple(s for _, s in js)
        return None

    decompose.ops = ops
    decompose.stats = stats
    return decompose


# ---------------------------------------------------------------------------
# Small values of (e1(t), e2(t)) by lattice reduction
# ---------------------------------------------------------------------------

def _lll(rows):
    from fpylll import LLL, IntegerMatrix

    A = IntegerMatrix.from_matrix(rows)
    LLL.reduction(A)
    return [[A[i, j] for j in range(A.ncols)] for i in range(A.nrows)]


def _roots_small(u: int, v: int, p: int, X: int):
    """Integer roots x1, x2 in [0, X) of x^2 - u x + v (over Z)."""
    from math import isqrt

    d = u * u - 4 * v
    if d < 0:
        return None
    s = isqrt(d)
    if s * s != d or (u + s) % 2:
        return None
    x1, x2 = (u + s) // 2, (u - s) // 2
    if 0 <= x2 and x1 < X:
        return x1, x2
    return None


def _t_from(u, v, al, be, p):
    """The t in F_p with e1(t) = u and e2(t) = v (mod p), if any."""
    out = []
    # al2 t^2 + al1 t + al0 - u = 0 and the same for be; eliminate t^2 -> linear in t
    a2, a1, a0 = al[2], al[1], (al[0] - u) % p
    b2, b1, b0 = be[2], be[1], (be[0] - v) % p
    lin1 = (a1 * b2 - b1 * a2) % p
    lin0 = (a0 * b2 - b0 * a2) % p
    cands = []
    if lin1:
        cands = [(-lin0 * pow(lin1, -1, p)) % p]
    elif lin0 == 0:  # dependent: solve the first quadratic
        if a2:
            d = (a1 * a1 - 4 * a2 * a0) % p
            s = sqrt_mod(d, p)
            if s is not None:
                i2 = pow(2 * a2, -1, p)
                cands = [(-a1 + s) * i2 % p, (-a1 - s) * i2 % p]
        elif a1:
            cands = [(-a0 * pow(a1, -1, p)) % p]
    for t in cands:
        if (a2 * t * t + a1 * t + a0) % p == 0 and (b2 * t * t + b1 * t + b0) % p == 0:
            out.append(t)
    return out


def lattice_try(p: int, al, be, ell: int, variant: str = "uv", nvec: int = 6):
    """Candidates (t, x1, x2) with e1(t) = x1 + x2, e2(t) = x1 x2, x1, x2 < 2^ell, from LLL.

    variant "t": the relaxation in the monomials (1, t, t^2) with z1 = t, z2 = t^2 treated as
    independent unknowns (Kannan embedding of the target column z0 = 1, (e1, e2) scaled to
    the box U = 2^(ell+1), V = 2^(2 ell)). Two free unknowns against two constraints mod p:
    the relaxed lattice contains a point for every (e1, e2), so a short vector carries no
    information about z2 = z1^2 (it holds with probability ~ 1/p).
    variant "uv": impose z2 = z1^2 by eliminating t: Q(u, v) = Res_t(e1 - u, e2 - v) = 0 mod p,
    a quadratic in (u, v); linearise in the monomials (1, u, v, u^2, u v, v^2), scale each to
    its bound and reduce; the genuine (1, u, v, ...) is the shortest vector only if the
    product of the monomial bounds U^4 V^4 = 2^(12 ell + 4) is below about p.
    """
    U, V = 1 << (ell + 1), 1 << (2 * ell)
    X = 1 << ell
    out = []
    if variant == "t":
        # columns: e1 * V/U-scaled, e2, z0 (weight V), z1, z2 (weight 0 would be degenerate: use 1)
        su, sv = V // U, 1
        rows = [[al[0] * su, be[0] * sv, V, 0, 0],
                [al[1] * su, be[1] * sv, 0, 1, 0],
                [al[2] * su, be[2] * sv, 0, 0, 1],
                [p * su, 0, 0, 0, 0],
                [0, p * sv, 0, 0, 0]]
        for r in _lll(rows):
            if abs(r[2]) != V:
                continue
            sg = 1 if r[2] > 0 else -1
            u, v = sg * r[0] // su, sg * r[1] // sv
            z1, z2 = (sg * r[3]) % p, (sg * r[4]) % p
            if z2 != z1 * z1 % p:
                continue
            rt = _roots_small(u, v, p, X)
            if rt:
                out.append((z1, *rt))
        return out
    # variant uv: Q(u, v) = D (a1 (v - b0) - b1 (u - a0)) - ((u - a0) b2 - a2 (v - b0))^2
    a0, a1, a2 = al
    b0, b1, b2 = be
    D = (a1 * b2 - a2 * b1) % p
    # expand in monomials 1, u, v, u^2, uv, v^2 (mod p)
    # L1 = (u - a0) b2 - a2 (v - b0) = b2 u - a2 v + c1,  c1 = -a0 b2 + a2 b0
    # L2 = a1 (v - b0) - b1 (u - a0) = -b1 u + a1 v + c2, c2 = -a1 b0 + b1 a0
    c1 = (-a0 * b2 + a2 * b0) % p
    c2 = (-a1 * b0 + b1 * a0) % p
    q = [(D * c2 - c1 * c1) % p,
         (D * -b1 - 2 * b2 * c1) % p,
         (D * a1 + 2 * a2 * c1) % p,
         (-b2 * b2) % p,
         (2 * b2 * a2) % p,
         (-a2 * a2) % p]
    bounds = [1, U, V, U * U, U * V, V * V]
    if q[0] == 0:
        return out
    big = V * V
    sc = [big // b for b in bounds]
    i0 = pow(q[0], -1, p)
    rows = [[p * sc[0]] + [0] * 5]
    for i in range(1, 6):
        r = [0] * 6
        r[0] = (-q[i] * i0 % p) * sc[0]
        r[i] = sc[i]
        rows.append(r)
    for r in _lll(rows)[:nvec]:
        z = [c // s for c, s in zip(r, sc)]
        if z[0] == 0:
            continue
        sg = 1 if z[0] > 0 else -1
        if abs(z[0]) != 1:
            continue
        u, v = sg * z[1], sg * z[2]
        rt = _roots_small(u, v, p, X)
        if not rt:
            continue
        for t in _t_from(u % p, v % p, al, be, p):
            out.append((t, *rt))
    return out


# ---------------------------------------------------------------------------
# Brute force for agreement checks
# ---------------------------------------------------------------------------

def brute_signed(E: Curve, fb: list[Point], R: Point, m: int) -> set:
    """Every sorted signed m-subset (distinct indices) of fb summing to R, as ((j, s), ...)."""
    out = set()
    for js in combinations(range(len(fb)), m):
        for ss in product((1, -1), repeat=m):
            T = None
            for j, s in zip(js, ss):
                T = E.add(T, fb[j] if s == 1 else E.neg(fb[j]))
            if T == R:
                out.add(tuple(zip(js, ss)))
    return out
