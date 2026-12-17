#!/usr/bin/env python3
"""The Section 5 family computation over F_p[S] (Zhang preprint sec. 5).

Family (eq:family), input curve coefficients a_i, input base points
(x_j, y_j), nodal parameters u_j != 0, +-1, pairwise distinct up to
inversion:

    xi_j = u_j/(1-u_j)^2
    a_1(S) = 1 + (a_1-1) S,   a_i(S) = a_i S (i = 2,3,4)
    a_6(S) = S + (a_6-1) S^2, x_j(S) = xi_j + (x_j - xi_j) S

so E_1 = E with the input points and E_0 is the nodal curve
y^2 + xy = x^3.  D(S) = prod_j E_j(S) * prod_{i<j}(x_j(S)-x_i(S)),
E_j = L_j^2 + 4N_j = Z_j^2 with L_j = a_1(S)x_j(S)+a_3(S),
N_j = x_j(S)^3 + a_2(S)x_j(S)^2 + a_4(S)x_j(S) + a_6(S).

A value is Val = (N, m) meaning N / D(S)^m, where N is an element of
A = F_p[S][Y1,Y2]/(Y1^2+L1Y1-N1, Y2^2+L2Y2-N2) stored as four
polynomials in S on the free basis 1, Y1, Y2, Y1Y2.  The divisions
occurring in the net formulas are by divisors of D(S) (scalar) or by
Z_j, and 1/Z_j = Z_j/E_j with E_j scalar, so the form is closed.
"""

from s5core import (padd, psub, pmul, pscale, pdeg, pdiv_exact, binom,
                    alg_mul, alg_add, alg_sub, alg_scale, alg_zero,
                    alg_unit, alg_project)
from itertools import permutations


def _sp(c, p):
    """Scalar polynomial c."""
    return [c % p] if c % p else []


class Family:
    def __init__(self, p, coeffs, bases, u):
        self.p = p
        self.s = len(bases)
        a1, a2, a3, a4, a6 = (c % p for c in coeffs)
        assert 1 <= self.s <= 2 and len(u) == self.s
        for j, uj in enumerate(u):
            uj %= p
            assert uj != 0 and (uj - 1) % p != 0 and (uj + 1) % p != 0
            for k in range(j):
                uk = u[k] % p
                assert (uj - uk) % p != 0
                assert (pow(uj, p - 2, p) - uk) % p != 0
        self.u = [x % p for x in u]
        self.xi = [uj * pow(pow((1 - uj) % p, 2, p), p - 2, p) % p
                   for uj in self.u]
        self.y = [yj % p for _, yj in bases]
        self.xj_in = [xj % p for xj, _ in bases]

        # family coefficients as polynomials in S
        self.a1S = padd([1, (a1 - 1) % p], [], p)
        self.a2S = [0, a2]
        self.a3S = [0, a3]
        self.a4S = [0, a4]
        self.a6S = padd([0, 1], pscale([0, 0, 1], (a6 - 1) % p, p), p)

        self.L, self.N, self._xjs = [], [], []
        for j, (xj, yj) in enumerate(bases):
            xjS = padd(_sp(self.xi[j], p), pscale([0, (xj - self.xi[j]) % p],
                                                  1, p), p)
            self._xjs.append(xjS)
            self.L.append(padd(pmul(self.a1S, xjS, p), self.a3S, p))
            n = pmul(xjS, pmul(xjS, xjS, p), p)
            n = padd(n, pmul(self.a2S, xjS, p), p)
            n = padd(n, pmul(self.a4S, xjS, p), p)
            self.N.append(padd(n, self.a6S, p))
        self.E = [padd(pmul(L, L, p), pscale(n, 4, p), p)
                  for L, n in zip(self.L, self.N)]
        D = _sp(1, p)
        for E in self.E:
            D = pmul(D, E, p)
        for i in range(self.s):
            for j in range(i + 1, self.s):
                D = pmul(D, psub(self._xjs[j], self._xjs[i], p), p)
        self.D = D
        self._wcache = {}
        self._zcache = {}

    # ------------------------------------------------------------- Vals
    def vzero(self):
        return (alg_zero(), 0)

    def vone(self):
        return (((_sp(1, self.p), [], [], []), 0))

    def vmul(self, a, b):
        return (alg_mul(a[0], b[0], self.p, self.L, self.N), a[1] + b[1])

    def vadd(self, a, b):
        p = self.p
        na, ma = a
        nb, mb = b
        if ma == mb:
            return (alg_add(na, nb, p), ma)
        if ma < mb:
            na, ma, nb, mb = nb, mb, na, ma
        fac = self.Dpow(ma - mb)
        return (alg_add(na, tuple(pmul(x, fac, p) for x in nb), p), ma)

    def vsub(self, a, b):
        neg = tuple(list(((-c) % self.p) for c in x) for x in b[0])
        return self.vadd(a, (neg, b[1]))

    def vscale(self, a, c):
        return (tuple(pscale(x, c, self.p) for x in a[0]), a[1])

    def vscale_poly(self, a, g):
        """Multiply by a scalar polynomial in S."""
        return (tuple(pmul(x, g, self.p) for x in a[0]), a[1])

    def Dpow(self, k):
        r = _sp(1, self.p)
        for _ in range(k):
            r = pmul(r, self.D, self.p)
        return r

    def vsdiv_scalar(self, a, g):
        """Divide by a scalar polynomial g with g | D(S)^k for some k.

        N/D^m / g = N*(D^k/g) / D^(m+k).  The exponents occurring in
        eq. (4.conf) are Delta_ij^{m_i m_j}, so k can exceed 1; it is
        found by trial division of D^k by g (every Delta_ij divides D)."""
        p = self.p
        gs = [c % p for c in g]
        assert pdeg(gs) >= 0, "zero scalar divisor"
        Dk = _sp(1, p)
        for k in range(1, 4097):
            Dk = pmul(Dk, self.D, p)
            try:
                fac = pdiv_exact(Dk, gs, p)
            except AssertionError:
                continue
            return (tuple(pmul(x, fac, p) for x in a[0]), a[1] + k)
        raise AssertionError("scalar divisor divides no power of D(S)")

    def vsdiv_Z(self, a, j):
        """Divide by Z_j = 2Y_j + L_j via 1/Z_j = Z_j/E_j."""
        p = self.p
        fac = pdiv_exact(self.D, self.E[j], p)
        prod = alg_mul(a[0], self.zval(j)[0], p, self.L, self.N)
        return (tuple(pmul(x, fac, p) for x in prod), a[1] + 1)

    def zval(self, j):
        """Z_j = L_j + 2 Y_j as an A-element: coord 0 is the scalar L_j,
        the Y_j coefficient lives at basis index 1+j (basis 1, Y_0, Y_1,
        Y_0Y_1)."""
        if j in self._zcache:
            return self._zcache[j]
        n = [[], [], [], []]
        n[0] = list(self.L[j])
        n[1 + j] = [2]
        self._zcache[j] = (tuple(n), 0)
        return self._zcache[j]

    def alg_is_zero(self, n):
        return all(len(x) == 0 for x in n)

    def scalar_part(self, a):
        """If a Val is a scalar polynomial in S (all Y-coordinates zero
        and m = 0), return it; else None."""
        n, m = a
        if m != 0:
            return None
        if any(len(n[k]) for k in (1, 2, 3)):
            return None
        return n[0]

    def alg_eq(self, n1, n2):
        p = self.p
        for x, y in zip(n1, n2):
            xs = list(x) + [0] * (max(len(x), len(y)) - len(x))
            ys = list(y) + [0] * (max(len(x), len(y)) - len(y))
            if any((c1 - c2) % p for c1, c2 in zip(xs, ys)):
                return False
        return True

    def val_eq_one(self, a):
        """N/D^m == 1 as a rational function, i.e. N == D^m."""
        n, m = a
        return self.alg_eq(n, (self.Dpow(m), [], [], []))

    def val_eq_Z(self, a, j):
        """N/D^m == Z_j, i.e. N == D^m * Z_j."""
        n, m = a
        target = tuple(pmul(x, self.Dpow(m), self.p)
                       for x in self.zval(j)[0])
        return self.alg_eq(n, target)

    # --------------------------------------------------------- net values
    def w_base(self, v):
        """Confluent determinant eq. (4.conf), family version."""
        key = tuple(v)
        if key in self._wcache:
            return self._wcache[key]
        p = self.p
        u = sum(abs(a) for a in v)
        if u == 0:
            self._wcache[key] = self.vzero()
            return self.vzero()
        z = self.vone()
        mmat = []
        for i in range(len(v)):
            vi = v[i]
            if vi == 0:
                continue
            m = abs(vi)
            eps = 1 if vi > 0 else -1
            h = m * (m - 1) // 2
            if h % 2 == 1:
                z = self.vmul(z, (([-1], [], [], []), 0))
            exp_sign = m * u + sum(m * abs(a) for a in v[i + 1:])
            if eps == -1 and exp_sign % 2 == 1:
                z = self.vmul(z, (([-1], [], [], []), 0))
            base = self.zval(i)[0]
            if eps == 1:
                # Rust: neg_eps_z = -Z when eps == 1, +Z when eps == -1,
                # i.e. the factor is (-eps*Z_i)^h.
                base = tuple(list(((-c) % p) for c in x) for x in base)
            for _ in range(h):
                z = self.vmul(z, (base, 0))
            for j in range(i + 1, len(v)):
                if v[j] * vi > 0:
                    diff = psub(self._xjs[j], self._xjs[i], p)
                    g = _sp(1, p)
                    for _ in range(m * abs(v[j])):
                        g = pmul(g, diff, p)
                    z = self.vsdiv_scalar(z, g)
            # branch expansion b_h at eps*R_i: b_0 is the eps-branch
            # ordinate, Y_i for eps=+1 and -Y_i - L_i for eps=-1.
            if eps == 1:
                b0 = alg_unit(p, 1 + i)
            else:
                b0 = alg_sub(alg_scale(alg_unit(p, 1 + i), -1, p),
                             (self.L[i], [], [], []), p)
            b = [(b0, 0)]
            facZ = pdiv_exact(self.D, self.E[i], p)
            zi = self.zval(i)[0]
            if eps == -1:
                zi = tuple(list(((-c) % p) for c in x) for x in zi)
            for d in range(1, m):
                nd = self._shift_coeff(i, d)
                conv = self.vscale_poly(b[-1], self.a1S)
                for j in range(1, d):
                    conv = self.vadd(conv, self.vmul(b[j], b[d - j]))
                num = self.vsub(((nd, [], [], []), 0), conv)
                # divide by (eps Z_i): numerator * (eps Z_i) * (D/E_i)
                prod = alg_mul(num[0], zi, p, self.L, self.N)
                prod = tuple(pmul(x, facZ, p) for x in prod)
                b.append((prod, num[1] + 1))
            # matrix rows: row (i, d), columns f_1..f_u
            for d in range(m):
                row = [(((_sp(1, p) if d == 0 else [], [], [], []), 0))]
                for jcol in range(2, u + 1):
                    if jcol % 2 == 0:
                        n = jcol // 2
                        if d > n:
                            row.append(self.vzero())
                        else:
                            sc = pmul(_sp(binom(n, d, p), p),
                                      pow_poly(self._xjs[i], n - d, p), p)
                            row.append((((sc, [], [], []), 0)))
                    else:
                        n = (jcol - 3) // 2
                        acc = self.vzero()
                        for l in range(0, d + 1):
                            if l >= len(b):
                                continue
                            e1, e2 = d - l, b[l][1]
                            if e1 < 0 or n - e1 < 0:
                                continue
                            coef = binom(n, e1, p)
                            if not coef:
                                continue
                            sc = pmul(_sp(coef, p),
                                      pow_poly(self._xjs[i], n - e1, p), p)
                            prod = tuple(pmul(b[l][0][k], sc, p)
                                         for k in range(4))
                            acc = self.vadd(acc, (prod, e2))
                        row.append(acc)
                mmat.append(row)
        det = self._det_leibniz(mmat)
        res = self.vmul(det, z)
        self._wcache[key] = res
        return res

    def _shift_coeff(self, j, d):
        """[w^d] N_j(x_j(S)+w): d=1: 3x^2+2a2(S)x+a4(S); d=2: 3x+a2(S); 3: 1."""
        p = self.p
        xjS = self._xjs[j]
        if d == 1:
            return padd(padd(pscale(pmul(xjS, xjS, p), 3, p),
                             pscale(pmul(self.a2S, xjS, p), 2, p), p),
                        self.a4S, p)
        if d == 2:
            return padd(pscale(xjS, 3, p), self.a2S, p)
        if d == 3:
            return _sp(1, self.p)
        return []

    def _det_leibniz(self, mmat):
        n = len(mmat)
        if n == 1:
            return mmat[0][0]
        res = self.vzero()
        one = ((_sp(1, self.p), [], [], []), 0)
        for perm in permutations(range(n)):
            term = one
            for r in range(n):
                term = self.vmul(term, mmat[r][perm[r]])
            if _perm_sign(perm) < 0:
                term = self.vscale(term, -1)
            res = self.vadd(res, term)
        return res

    def w(self, v):
        key = tuple(v)
        if key in self._wcache:
            return self._wcache[key]
        norm = sum(abs(a) for a in v)
        if norm == 0:
            val = self.vzero()
        elif norm <= 4:
            val = self.w_base(v)
        else:
            if any(a % 2 != 0 for a in v):
                b = [a % 2 for a in v]
            else:
                b = [2] + [0] * (len(v) - 1)
            wb = self.w_base(b)
            if self.alg_is_zero(wb[0]):
                raise AssertionError(
                    "W_b vanished for admissible halving vector")
            uu = [(a + c) // 2 for a, c in zip(v, b)]
            wvec = [(a - c) // 2 for a, c in zip(v, b)]
            up = uu[:]
            um = uu[:]
            wp = wvec[:]
            wm = wvec[:]
            up[0] += 1
            um[0] -= 1
            wp[0] += 1
            wm[0] -= 1
            t1 = self.vmul(self.vmul(self.w(up), self.w(um)),
                           self.vmul(self.w(wvec), self.w(wvec)))
            t2 = self.vmul(self.vmul(self.w(wp), self.w(wm)),
                           self.vmul(self.w(uu), self.w(uu)))
            diff = self.vsub(t1, t2)
            # W_v = (W_{u+e}W_{u-e}W_w^2 - W_{w+e}W_{w-e}W_u^2) / W_b.
            # W_b is 1 (b with a single odd coordinate), a scalar
            # polynomial dividing D(S) (e.g. b = e_1+e_2 gives
            # x_1(S)-x_0(S)), or Z_j (b = 2e_1, all-even v).
            if self.val_eq_one(wb):
                val = diff
            else:
                g = self.scalar_part(wb)
                if g is not None and len(g):
                    val = self.vsdiv_scalar(diff, g)
                else:
                    jj = [j for j in range(self.s) if self.val_eq_Z(wb, j)]
                    if len(jj) != 1:
                        raise AssertionError(
                            "halving base is not 1, a scalar divisor of D, "
                            "or a single Z_j")
                    val = self.vsdiv_Z(diff, jj[0])
        self._wcache[key] = val
        return val

    def at_one(self, val):
        """Evaluate Val at S=1 with Y_j -> y_j: an F_p scalar."""
        p = self.p
        n, m = val
        coords = [eval_at_1(x, p) for x in n]
        r = coords[0] + coords[1] * self.y[0]
        if self.s == 2:
            r = (r + coords[2] * self.y[1]
                 + coords[3] * self.y[0] * self.y[1]) % p
        D1 = eval_at_1(self.D, p)
        return r * pow(pow(D1, m, p), p - 2, p) % p

    # ------------------------------------------------- quotients and gates
    def p3_coeffs(self):
        """Coefficients c_j of eq. (4.regular) for b=3, as polynomials in
        S.  C_{3,v} = sum_j c_j X_v^j (W_v^2)^{4-j} with
        (c_0,...,c_4) = (b_8, 3 b_6, 3 b_4, b_2, 3), the division
        polynomial P_3 = 3x^4+b_2 x^3+3b_4 x^2+3b_6 x+b_8 of the family
        curve with invariants b_2=a_1^2+4a_2, b_4=2a_4+a_1a_3,
        b_6=a_3^2+4a_6, b_8=a_1^2a_6+4a_2a_6-a_1a_3a_4+a_2a_3^2-a_4^2.
        Verified against the direct F_47 oracle (W_{3v}/W_v) at S=1,
        including the W_v=0 hit case where both sides give 3 X_v^4."""
        p = self.p
        if getattr(self, "_c3cache", None) is not None:
            return self._c3cache
        a1, a2, a3, a4, a6 = self.a1S, self.a2S, self.a3S, self.a4S, self.a6S
        neg = lambda x: pscale(x, (-1) % p, p)
        b2 = padd(pmul(a1, a1, p), pscale(a2, 4, p), p)
        b4 = padd(pscale(a4, 2, p), pmul(a1, a3, p), p)
        b6 = padd(pmul(a3, a3, p), pscale(a6, 4, p), p)
        b8 = padd(padd(pmul(pmul(a1, a1, p), a6, p),
                       pscale(pmul(a2, a6, p), 4, p), p),
                  padd(neg(pmul(pmul(a1, a3, p), a4, p)),
                       padd(pmul(pmul(a2, a3, p), a3, p),
                            neg(pmul(a4, a4, p)), p), p), p)
        self._c3cache = [b8, pscale(b6, 3, p), pscale(b4, 3, p), b2,
                         _sp(3, p)]
        return self._c3cache

    def x_regular(self, v):
        """X_v = x_1(S) W_v^2 - W_{v+e} W_{v-e}  (eq. (4.regular))."""
        wv = self.w(v)
        w2 = self.vmul(wv, wv)
        vp = list(v)
        vp[0] += 1
        vm = list(v)
        vm[0] -= 1
        term = self.vscale_poly(w2, self._xjs[0])
        return self.vsub(term, self.vmul(self.w(vp), self.w(vm)))

    def _c3(self, v):
        """C_{3,v} = sum_{j=0}^{4} c_j X_v^j (W_v^2)^{4-j}."""
        cs = self.p3_coeffs()
        wv = self.w(v)
        W2 = self.vmul(wv, wv)
        X = self.x_regular(v)
        Xp = [self.vone()]
        for _ in range(4):
            Xp.append(self.vmul(Xp[-1], X))
        Wp = [self.vone()]
        for _ in range(4):
            Wp.append(self.vmul(Wp[-1], W2))
        total = self.vzero()
        for j in range(5):
            term = self.vscale_poly(self.vmul(Xp[j], Wp[4 - j]), cs[j])
            total = self.vadd(total, term)
        return total

    def c_quot(self, b, v):
        """C_{b,v} for odd positive b, division-free via eq. (4.regular)
        at b=3 and eq. (4.composition) C_{bc,v}=C_{b,cv} C_{c,v} above."""
        assert b > 0 and b % 2 == 1
        if b == 1:
            return self.vone()
        if b == 3:
            return self._c3(v)
        assert b % 3 == 0, "general b needs full division-polynomial table"
        # b = 3 * q with q odd > 1:  C_{b,v} = C_{3, q v} * C_{q, v}.
        q = b // 3
        qv = [a * q for a in v]
        return self.vmul(self._c3(qv), self.c_quot(q, v))

    def omega(self, v, endpoints):
        """Gate Omega(v) of eq. (3.9) as a Val."""
        e = [0] * self.s
        e[0] = 1
        total = self.vzero()
        for j in range(len(endpoints) - 1):
            bj = endpoints[j + 1] - endpoints[j]
            term = self.c_quot(bj, v)
            idx = [a * (endpoints[j + 1] + endpoints[j]) + 2 * e[k]
                   for k, a in enumerate(v)]
            term = self.vmul(term, self.w(idx))
            for h in range(len(endpoints)):
                if h != j and h != j + 1:
                    idx2 = [a * endpoints[h] + e[k] for k, a in enumerate(v)]
                    wv = self.w(idx2)
                    term = self.vmul(term, self.vmul(wv, wv))
            total = self.vadd(total, term)
        return total

    def sphere_sum(self, c, k, j, b_radix, endpoints):
        if k == 0:
            if j != 0:
                return self.vzero()
            v = [c] if self.s == 1 else [c, -1]
            return self.omega(v, endpoints)
        p = self.p
        r = int(round(j ** 0.5))
        while (r + 1) ** 2 <= j:
            r += 1
        while r * r > j:
            r -= 1
        place = b_radix ** (k - 1)
        total = self.vzero()
        for x in range(-r, r + 1):
            xx = x * x
            if xx > j:
                continue
            v0 = c + x * place
            v = [v0] if self.s == 1 else [v0, -1]
            total = self.vadd(total, self.sphere_sum(v0, k - 1, j - xx,
                                                     b_radix, endpoints))
        return total


def eval_at_1(poly, p):
    return sum((c if i < len(poly) else 0) for i, c in enumerate(poly)) % p


def _perm_sign(perm):
    n = len(perm)
    sign = 1
    seen = [False] * n
    for i in range(n):
        if seen[i]:
            continue
        j, length = i, 0
        while not seen[j]:
            seen[j] = True
            j = perm[j]
            length += 1
        if length % 2 == 0:
            sign = -sign
    return sign


def pow_poly(base, e, p):
    r = [1]
    b = base
    while e > 0:
        if e & 1:
            r = pmul(r, b, p)
        b = pmul(b, b, p)
        e >>= 1
    return r