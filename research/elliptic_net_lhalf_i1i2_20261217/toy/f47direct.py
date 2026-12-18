#!/usr/bin/env python3
"""Direct (concrete-field) elliptic net for the I2 toy.

Python port of src/cryptanalysis/elliptic_net_lhalf.rs (crypto repo,
PR #8444): confluent-determinant base case for ||v||_1 <= 4, Ward
halving above, regularized quotients C_{b,v}, and the gate Omega(v)
of eq. (3.9).  Used to compute the ground-truth sphere sums that the
Section 5 family computation must reproduce.
"""

from s5core import binom


def addm(x, y, p):
    return (x + y) % p


def subm(x, y, p):
    return (x - y) % p


def mulm(x, y, p):
    return x * y % p


def powm(x, e, p):
    r = 1
    b = x % p
    while e > 0:
        if e & 1:
            r = r * b % p
        b = b * b % p
        e >>= 1
    return r


def invm(x, p):
    return powm(x % p, p - 2, p)


class Curve:
    def __init__(self, p, coeffs):
        self.p = p
        self.a1, self.a2, self.a3, self.a4, self.a6 = coeffs

    def ell(self, x):
        return addm(mulm(self.a1, x, self.p), self.a3, self.p)

    def nn(self, x):
        return addm(addm(addm(powm(x, 3, self.p),
                              mulm(self.a2, mulm(x, x, self.p), self.p),
                              self.p),
                        mulm(self.a4, x, self.p), self.p),
                    self.a6, self.p)

    def zfun(self, x, y):
        return addm(mulm(2 % self.p, y, self.p), self.ell(x), self.p)

    def on_curve(self, pt):
        if pt is None:
            return True
        x, y = pt
        return addm(mulm(y, y, self.p), mulm(self.ell(x), y, self.p),
                    self.p) == self.nn(x)

    def neg(self, pt):
        if pt is None:
            return None
        x, y = pt
        return (x, subm(0, addm(y, self.ell(x), self.p), self.p))

    def add(self, pp, qq):
        if pp is None:
            return qq
        if qq is None:
            return pp
        px, py = pp
        qx, qy = qq
        p = self.p
        if px == qx:
            if pp == self.neg(qq):
                return None
            num = subm(addm(addm(mulm(3 % p, mulm(px, px, p), p),
                                 mulm(mulm(2 % p, self.a2, p), px, p), p),
                           self.a4, p),
                       mulm(self.a1, py, p), p)
            lam = mulm(num, invm(self.zfun(px, py), p), p)
        else:
            lam = mulm(subm(qy, py, p), invm(subm(qx, px, p), p), p)
        r = subm(subm(addm(mulm(lam, lam, p), mulm(self.a1, lam, p), p),
                      0, p),
                 self.a2, p)
        r = subm(r, addm(px, qx, p), p)
        yraw = addm(mulm(lam, subm(r, px, p), p), py, p)
        return self.neg((r, yraw))

    def mul(self, n, pt):
        if n < 0:
            return self.mul(-n, self.neg(pt))
        r = None
        b = pt
        while n > 0:
            if n & 1 == 1:
                r = self.add(r, b)
            b = self.add(b, b)
            n >>= 1
        return r

    def order(self):
        pts = 0
        for x in range(self.p):
            for y in range(self.p):
                if self.on_curve((x, y)):
                    pts += 1
        return 1 + pts


def det_mod(a, p):
    n = len(a)
    a = [row[:] for row in a]
    d = 1
    for i in range(n):
        piv = None
        for j in range(i, n):
            if a[j][i] % p != 0:
                piv = j
                break
        if piv is None:
            return 0
        if i != piv:
            a[i], a[piv] = a[piv], a[i]
            d = subm(0, d, p)
        pivv = a[i][i] % p
        d = mulm(d, pivv, p)
        iv = invm(pivv, p)
        for r in range(i + 1, n):
            u = mulm(a[r][i] % p, iv, p)
            if u != 0:
                for c in range(i + 1, n):
                    a[r][c] = subm(a[r][c] % p, mulm(u, a[i][c] % p, p), p)
    return d


class FastNet:
    def __init__(self, curve, bases):
        assert 1 <= len(bases) <= 2
        for q in bases:
            assert curve.on_curve(q) and curve.zfun(q[0], q[1]) != 0
        self.curve = curve
        self.bases = bases
        self.cache = {}
        self.base_cache = {}

    def point(self, v):
        acc = None
        for c, base in zip(v, self.bases):
            acc = self.curve.add(acc, self.curve.mul(c, base))
        return acc

    def _mono(self, x, n, d, p):
        if d > n:
            return 0
        return mulm(binom(n, d, p), powm(x, n - d, p), p)

    def w_base(self, v):
        key = tuple(v)
        if key in self.base_cache:
            return self.base_cache[key]
        curve = self.curve
        p = curve.p
        cc = (curve.a1, curve.a2, curve.a3, curve.a4, curve.a6)
        u = sum(abs(a) for a in v)
        if u == 0:
            return 0
        z = 1
        mmat = []
        for i in range(len(v)):
            vi = v[i]
            if vi == 0:
                continue
            x, y = self.bases[i]
            m = abs(vi)
            eps = 1 if vi > 0 else -1
            h = m * (m - 1) // 2
            z = mulm(z, 1 if h % 2 == 0 else p - 1, p)
            sumtail = sum(m * abs(a) for a in v[i + 1:])
            exp_sign = m * u + sumtail
            if eps == -1 and exp_sign % 2 == 1:
                z = mulm(z, p - 1, p)
            neg_eps_z = subm(0, curve.zfun(x, y), p) if eps == 1 \
                else curve.zfun(x, y)
            z = mulm(z, powm(neg_eps_z, h, p), p)
            for j in range(i + 1, len(v)):
                if v[j] * vi > 0:
                    xj = self.bases[j][0]
                    diff = subm(xj, x, p)
                    z = mulm(z, powm(invm(diff, p), m * abs(v[j]), p), p)
            b = [y if eps == 1 else curve.neg((x, y))[1]]
            zz = curve.zfun(x, y)
            denom = zz if eps == 1 else subm(0, zz, p)
            inv_denom = invm(denom, p)
            for d in range(1, m):
                if d == 1:
                    nd = addm(addm(mulm(3 % p, mulm(x, x, p), p),
                                   mulm(mulm(2 % p, cc[1], p), x, p), p),
                              cc[3], p)
                elif d == 2:
                    nd = addm(mulm(3 % p, x, p), cc[1], p)
                elif d == 3:
                    nd = 1 % p
                else:
                    nd = 0
                conv = mulm(cc[0], b[-1], p)
                for j in range(1, d):
                    conv = addm(conv, mulm(b[j], b[d - j], p), p)
                b.append(mulm(subm(nd, conv, p), inv_denom, p))
            for d in range(m):
                row = [1 % p if d == 0 else 0]
                for j in range(2, u + 1):
                    if j % 2 == 0:
                        row.append(self._mono(x, j // 2, d, p))
                    else:
                        s = 0
                        for l in range(0, d + 1):
                            ml = b[l] if l < len(b) else 0
                            s = addm(s, mulm(ml, self._mono(x, (j - 3) // 2,
                                                     d - l, p), p), p)
                        row.append(s % p)
                mmat.append(row)
        det = det_mod(mmat, p)
        val = mulm(det, z, p) % p
        self.base_cache[key] = val
        return val

    def w(self, v):
        key = tuple(v)
        if key in self.cache:
            return self.cache[key]
        p = self.curve.p
        norm = sum(abs(a) for a in v)
        if norm == 0:
            val = 0
        elif norm <= 4:
            val = self.w_base(v)
        else:
            if any(a % 2 != 0 for a in v):
                b = [a % 2 for a in v]
            else:
                b = [2] + [0] * (len(v) - 1)
            wb = self.w_base(b)
            assert wb % p != 0, "W_b vanished for admissible halving vector"
            u = [(a + c) // 2 for a, c in zip(v, b)]
            wvec = [(a - c) // 2 for a, c in zip(v, b)]
            up = u[:]
            um = u[:]
            wp = wvec[:]
            wm = wvec[:]
            up[0] += 1
            um[0] -= 1
            wp[0] += 1
            wm[0] -= 1
            t1 = mulm(mulm(self.w(up), self.w(um), p),
                      powm(self.w(wvec), 2, p), p)
            t2 = mulm(mulm(self.w(wp), self.w(wm), p),
                      powm(self.w(u), 2, p), p)
            val = mulm(subm(t1, t2, p), invm(wb, p), p)
        self.cache[key] = val
        return val

    def x_regular(self, v):
        p = self.curve.p
        vp = v[:]
        vm = v[:]
        vp[0] += 1
        vm[0] -= 1
        lhs = mulm(self.bases[0][0] % p, powm(self.w(v), 2, p), p)
        return subm(lhs, mulm(self.w(vp), self.w(vm), p), p)

    def e(self):
        e = [0] * len(self.bases)
        e[0] = 1
        return e

    def c_quot(self, b, v):
        assert b > 0 and b % 2 == 1
        p = self.curve.p
        wv = self.w(v)
        if wv != 0:
            bv = [a * b for a in v]
            return mulm(self.w(bv), invm(wv, p), p)
        lb = (b * b - 1) // 2
        xv = self.x_regular(v)
        return mulm(b % p, powm(xv, lb, p), p)


def addv(u, v):
    return [a + b for a, b in zip(u, v)]


def scalev(m, v):
    return [a * m for a in v]


def build_chain(m, b_radix, g):
    assert m > 0 and m % 2 == 1
    assert b_radix >= 3 and b_radix % 2 == 1
    y = b_radix ** g
    digits = []
    mm = m
    while mm > 0:
        digits.append(mm % y)
        mm //= y
    place = 1
    terms = []
    for d in digits:
        while d > 0:
            if d % 2 == 0:
                terms.append((1, place))
                d -= 1
            else:
                terms.append((d, place))
                d = 0
        place *= y
    endpoints = [0]
    for c, pl in terms:
        endpoints.append(endpoints[-1] + c * pl)
    assert endpoints[-1] == m
    return endpoints


class WeightOracle:
    def __init__(self, curve, bases, endpoints, rank):
        self.net = FastNet(curve, bases)
        self.endpoints = endpoints
        self.rank = rank

    def vec_i(self, i):
        return [i] if self.rank == 1 else [i, -1]

    def omega(self, v):
        p = self.net.curve.p
        a = self.endpoints
        e = self.net.e()
        total = 0
        for j in range(len(a) - 1):
            b = a[j + 1] - a[j]
            term = self.net.c_quot(b, v)
            idx = addv(scalev(a[j + 1] + a[j], v), scalev(2, e))
            term = mulm(term, self.net.w(idx), p)
            for h in range(len(a)):
                if h != j and h != j + 1:
                    idx2 = addv(scalev(a[h], v), e)
                    term = mulm(term, powm(self.net.w(idx2), 2, p), p)
            total = addm(total, term, p)
        return total

    def omega_i(self, i):
        return self.omega(self.vec_i(i))

    def sphere_sum(self, c, k, j, b_radix):
        if k == 0:
            return self.omega_i(c) if j == 0 else 0
        p = self.net.curve.p
        r = int(j ** 0.5)
        while (r + 1) ** 2 <= j:
            r += 1
        while r * r > j:
            r -= 1
        place = b_radix ** (k - 1)
        total = 0
        for x in range(-r, r + 1):
            xx = x * x
            if xx > j:
                continue
            total = addm(total, self.sphere_sum(c + x * place, k - 1,
                                                j - xx, b_radix), p)
        return total

    def extract_witness(self, c, k, j, b_radix):
        if k == 0:
            if j == 0 and self.omega_i(c) != 0:
                return (c, [])
            return None
        r = int(j ** 0.5)
        while (r + 1) ** 2 <= j:
            r += 1
        while r * r > j:
            r -= 1
        place = b_radix ** (k - 1)
        for x in range(-r, r + 1):
            xx = x * x
            if xx > j:
                continue
            c2 = c + x * place
            s = self.sphere_sum(c2, k - 1, j - xx, b_radix)
            if s != 0:
                got = self.extract_witness(c2, k - 1, j - xx, b_radix)
                if got is not None:
                    return (got[0], [x] + got[1])
        return None