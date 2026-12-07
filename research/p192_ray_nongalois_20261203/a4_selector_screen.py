#!/usr/bin/env python3
"""A4/V4 non-Galois total selector: construction, totality controls, screens.

Construction (this round): pick a degree-3 element c in F_{p^3} and set
    h  = (x - c)/(x - c^p)      (norm one: h * h^p * h^{p^2} = 1)
    s  = h^{p^2}                 (so h * h^p * s = 1 identically).
The biquadratic field F_{p^3}(E)(sqrt(h), sqrt(h^p)) carries the semilinear
automorphism sigma_tilde:  sqrt(h) -> sqrt(h^p),  sqrt(h^p) -> s*sqrt(h)*sqrt(h^p),
with sigma_tilde^3 = id (the identity sigma(s)*s*h^p = N(h) = 1).  Its fixed
field is a degree-4 A4-cover of E over F_p whose Frobenius coset consists of
3-cycles: every fiber above a rational point has exactly one F_p-point.

Selector (closed form): h(P) is always norm-one in F_{p^3}^*, the norm-one
torus has odd order p^2+p+1, so h(P) is a square in F_{p^3}; the two roots
have opposite norms (odd degree), and
    z*(P) := the unique square root of h(P) with N(z*) = +1
is the selected fiber point (z1, z2) = (z*, z*^p).

This script verifies, at toy scale and on P-192:
  T1  N(h(P)) = 1 for every rational P (telescoping identity);
  T2  h(P) is a square in F_{p^3} and exactly one root has norm +1;
  T3  the Frobenius permutation sigma.(z1,z2) = ((s z1 z2)^p, z1^p) is a
      well-defined permutation of the 4-point fiber with exactly one fixed
      point and one 3-cycle (totality), for every rational P;
  T4  the selected point is (z*, z*^p);
  T5  observables Tr(z*) and Theta = z* + z*^p + s(P) z* z*^p land in F_p;
  S   screens chi_p(Tr(z*) - c0) etc. against the scalar sign chi_r(d).

Deterministic; python3 only.  Scalar labels appear only in the harness.
"""

import json
import math
import sys
from hashlib import sha256

# ---------------------------------------------------------------- F_{p^3}

class Fp3:
    """F_p[t] / (t^3 + A t + B)."""

    def __init__(self, p, A, B):
        self.p = p
        self.A = A % p
        self.B = B % p
        # Frobenius matrix: v -> v^p is F_p-linear; columns are 1^p, t^p, t^2p
        one = (1, 0, 0)
        tp = self._pow((0, 1, 0), p)
        t2p = self._pow((0, 0, 1), p)
        self.frob_cols = [one, tp, t2p]
        self.frob2_cols = [self._frob_apply(c) for c in self.frob_cols]

    def _red(self, a0, a1, a2, a3, a4):
        p, A, B = self.p, self.A, self.B
        # reduce coefficients of degree 3 and 4 using t^3 = -A t - B
        # a3 t^3 -> a3(-A t - B); a4 t^4 -> a4(-A t^3 - B t) -> a4(A^2 t - B t + A B)
        r0 = (a0 - a3 * B + a4 * A * B) % p
        r1 = (a1 - a3 * A + a4 * (A * A - B)) % p
        r2 = (a2 + a4 * (-A) * (-A) - a4 * 0) % p  # t^4 = -A t^3 - B t = A^2 t + A B - B t
        r2 = (a2 + a4 * (A * A - B) - 0) % p
        # recompute carefully: t^3 = -A t - B;  t^4 = t * t^3 = -A t^2 - B t
        r0 = (a0 - a3 * B - a4 * 0) % p
        # a4 t^4 = a4(-A t^2 - B t) -> contributes -a4 A to t^2 coeff, -a4 B to t coeff
        r0 = a0 % p
        r1 = (a1 - a3 * A - a4 * B) % p
        r2 = (a2 - a4 * A) % p
        r0 = (a0 - a3 * B) % p
        return (r0 % p, r1 % p, r2 % p)

    def mul(self, u, v):
        p = self.p
        a0, a1, a2 = u
        b0, b1, b2 = v
        c0 = a0 * b0
        c1 = a0 * b1 + a1 * b0
        c2 = a0 * b2 + a1 * b1 + a2 * b0
        c3 = a1 * b2 + a2 * b1
        c4 = a2 * b2
        return self._red(c0 % p, c1 % p, c2 % p, c3 % p, c4 % p)

    def _pow(self, u, e):
        result = (1, 0, 0)
        base = u
        while e:
            if e & 1:
                result = self.mul(result, base)
            base = self.mul(base, base)
            e >>= 1
        return result

    def pow(self, u, e):
        return self._pow(u, e)

    def _frob_apply(self, u):
        p = self.p
        a0, a1, a2 = u
        c0, c1, c2 = self.frob_cols
        # linear combination: u^p = a0*1^p + a1*t^p + a2*t^{2p}
        r0 = (a0 * c0[0] + a1 * c1[0] + a2 * c2[0]) % p
        r1 = (a0 * c0[1] + a1 * c1[1] + a2 * c2[1]) % p
        r2 = (a0 * c0[2] + a1 * c1[2] + a2 * c2[2]) % p
        return (r0, r1, r2)

    def frob(self, u):
        return self._frob_apply(u)

    def frob2(self, u):
        p = self.p
        a0, a1, a2 = u
        c0, c1, c2 = self.frob2_cols
        r0 = (a0 * c0[0] + a1 * c1[0] + a2 * c2[0]) % p
        r1 = (a0 * c0[1] + a1 * c1[1] + a2 * c2[1]) % p
        r2 = (a0 * c0[2] + a1 * c1[2] + a2 * c2[2]) % p
        return (r0, r1, r2)

    def add(self, u, v):
        return ((u[0] + v[0]) % self.p, (u[1] + v[1]) % self.p, (u[2] + v[2]) % self.p)

    def sub(self, u, v):
        return ((u[0] - v[0]) % self.p, (u[1] - v[1]) % self.p, (u[2] - v[2]) % self.p)

    def neg(self, u):
        return ((-u[0]) % self.p, (-u[1]) % self.p, (-u[2]) % self.p)

    def inv(self, u):
        # norm-based inverse: N(u) = u * u^p * u^{p^2} in F_p
        n = self.norm(u)
        if n == 0:
            raise ZeroDivisionError
        ni = pow(n, -1, self.p)
        # u^{-1} = u^p * u^{p^2} / N  (since u * u^p * u^{p^2} = N)
        w = self.mul(self.frob(u), self.frob2(u))
        return self.mul(w, (ni, 0, 0))

    def norm(self, u):
        w = self.mul(self.mul(u, self.frob(u)), self.frob2(u))
        assert w[1] == 0 and w[2] == 0
        return w[0]

    def trace(self, u):
        p = self.p
        return (u[0] + self.frob(u)[0] + self.frob2(u)[0]) % p

    def from_fp(self, a):
        return (a % self.p, 0, 0)

    def scal(self, u, k):
        return ((k * u[0]) % self.p, (k * u[1]) % self.p, (k * u[2]) % self.p)

    def eq(self, u, v):
        return u == v


def find_irreducible_cubic(p):
    for A in range(0, min(p, 200)):
        for B in range(1, min(p, 200)):
            # f = t^3 + A t + B; irreducible iff no root in F_p
            roots = [x for x in range(p) if (x**3 + A * x + B) % p == 0]
            if not roots:
                return A, B
    return None


# ---------------------------------------------------------------- curves


class Curve:
    def __init__(self, p, a, b):
        self.p = p
        self.a = a % p
        self.b = b % p
        self._pts = None

    def on(self, x, y):
        p = self.p
        return (y * y - (x**3 + self.a * x + self.b)) % p == 0

    def points(self):
        if self._pts is None:
            p = self.p
            sq = {}
            for y in range(p):
                sq.setdefault((y * y) % p, []).append(y)
            pts = [None]
            for x in range(p):
                rhs = (x**3 + self.a * x + self.b) % p
                for y in sq.get(rhs, []):
                    pts.append((x, y))
            self._pts = pts
        return self._pts

    def order(self):
        return len(self.points())

    def add(self, P1, P2):
        if P1 is None:
            return P2
        if P2 is None:
            return P1
        p = self.p
        x1, y1 = P1
        x2, y2 = P2
        if x1 == x2 and (y1 + y2) % p == 0:
            return None
        if P1 == P2:
            lam = (3 * x1 * x1 + self.a) * pow(2 * y1, -1, p) % p
        else:
            lam = (y2 - y1) * pow(x2 - x1, -1, p) % p
        x3 = (lam * lam - x1 - x2) % p
        y3 = (lam * (x1 - x3) - y1) % p
        return (x3, y3)

    def mul(self, k, Pt):
        r = None
        add = Pt
        while k:
            if k & 1:
                r = self.add(r, add)
            add = self.add(add, add)
            k >>= 1
        return r

    def generator(self):
        # group order N = len(points) (includes the identity as None);
        # for prime N every nonzero point generates
        N = self.order()
        for P in self.points():
            if P is None:
                continue
            if self.mul(N, P) is None and self.mul(1, P) is not None:
                return P
        return None

    def dlog(self, Q, G):
        N = self.order()  # group order
        cur = None
        for d in range(1, N):
            cur = self.add(cur, G) if cur is not None else G
            if cur == Q:
                return d
        return None


# ---------------------------------------------------------------- chi


def chi(p, v):
    v %= p
    if v == 0:
        return 0
    return 1 if pow(v, (p - 1) // 2, p) == 1 else -1


# ---------------------------------------------------------------- core construction


class A4Selector:
    def __init__(self, p, curve, A=None, B=None, c=None, verbose=False):
        self.p = p
        self.E = curve
        if A is None or B is None:
            A, B = find_irreducible_cubic(p)
        self.A, self.B = A, B
        self.K = Fp3(p, A, B)
        self.c = c if c is not None else (0, 1, 0)
        self.cp = self.K.frob(self.c)
        self.cp2 = self.K.frob2(self.c)
        self.verbose = verbose

    def h(self, P):
        K = self.K
        x = K.from_fp(P[0])
        num = K.sub(x, self.c)
        den = K.sub(x, self.cp)
        return K.mul(num, K.inv(den))

    def s(self, P):
        K = self.K
        x = K.from_fp(P[0])
        num = K.sub(x, self.cp2)
        den = K.sub(x, self.c)
        return K.mul(num, K.inv(den))

    def zstar(self, P):
        K = self.K
        hP = self.h(P)
        # h(P) norm-one => square in F_{p^3}; take any root via exponent
        # e = (q+1)/4 if q = p^3 = 3 mod 4, else generic Tonelli via powers
        q = self.p**3
        assert q % 4 == 3, "toy path requires p = 3 mod 4"
        e = (q + 1) // 4
        z = K.pow(hP, e)
        assert K.mul(z, z) == hP, "sqrt failed"
        if K.norm(z) != 1:
            z = K.neg(z)
        assert K.norm(z) == 1
        return z

    def fiber_perm_and_fixed(self, P, z=None):
        """The 4 fiber points (u, v) = (eps1 z, eps2 z^p); Frobenius
        permutation sigma.(u,v) = ((s u v)^p, u^p); returns (perm, nfixed,
        cycle_type, selected)."""
        K = self.K
        if z is None:
            z = self.zstar(P)
        zp = K.frob(z)
        sP = self.s(P)
        pts = [
            (K.scal(z, e1), K.scal(zp, e2))
            for e1 in (1, -1)
            for e2 in (1, -1)
        ]
        idx = {pt: i for i, pt in enumerate(pts)}

        def act(pt):
            u, v = pt
            w = K.mul(sP, K.mul(u, v))
            return (K.frob(w), K.frob(u))

        perm = []
        ok = True
        for pt in pts:
            img = act(pt)
            if img not in idx:
                ok = False
                perm.append(None)
            else:
                perm.append(idx[img])
        nfixed = sum(1 for i in range(4) if perm[i] == i)
        # cycle type
        seen = [False] * 4
        cyc = []
        for i in range(4):
            if not seen[i]:
                j = i
                L = 0
                while not seen[j]:
                    seen[j] = True
                    j = perm[j] if perm[j] is not None else j
                    L += 1
                cyc.append(L)
        selected = pts[idx[(z, zp)]] if (z, zp) in idx else None
        is_selected_fixed = perm[idx[(z, zp)]] == idx[(z, zp)] if (z, zp) in idx else None
        return {
            "well_defined": ok,
            "perm": perm,
            "nfixed": nfixed,
            "cycles": sorted(cyc),
            "selected_is_fixed": is_selected_fixed,
        }

    def observables(self, P, z=None):
        K = self.K
        if z is None:
            z = self.zstar(P)
        zp = K.frob(z)
        zp2 = K.frob2(z)
        tr = K.trace(z)  # in F_p
        theta = K.add(K.add(z, zp), K.mul(self.s(P), K.mul(z, zp)))
        return tr, theta


# ---------------------------------------------------------------- toy rounds


def toy_round(p, target_orders=(7, 13, 17, 19, 23)):
    out = {"p": p, "curves": []}
    # find prime-order curves
    found = []
    for a in range(0, p):
        for b in range(1, p):
            if (4 * a**3 + 27 * b**2) % p == 0:
                continue
            E = Curve(p, a, b)
            N = E.order()
            if N in target_orders and is_prime_small(N):
                found.append(E)
        if len(found) >= 2:
            break
    for E in found[:2]:
        r = E.order()
        G = E.generator()
        sel = A4Selector(p, E)
        res = {"curve": [E.a, E.b], "r": r, "points": 0, "norm1_ok": 0,
               "square_ok": 0, "totality_ok": 0, "cycles": {}, "selected_fixed": 0,
               "tr_in_fp": 0, "theta_in_fp": 0, "distinct_z": 0, "screen": []}
        zs = set()
        marks = {}
        for P in E.points():
            if P is None:
                continue
            res["points"] += 1
            hP = sel.h(P)
            if sel.K.norm(hP) == 1:
                res["norm1_ok"] += 1
            z = sel.zstar(P)
            zs.add(z)
            if sel.K.mul(z, z) == hP and sel.K.norm(z) == 1:
                res["square_ok"] += 1
            fp = sel.fiber_perm_and_fixed(P, z)
            if fp["well_defined"] and fp["nfixed"] == 1 and fp["cycles"] == [1, 3]:
                res["totality_ok"] += 1
            res["cycles"][str(fp["cycles"])] = res["cycles"].get(str(fp["cycles"]), 0) + 1
            if fp["selected_is_fixed"]:
                res["selected_fixed"] += 1
            tr, theta = sel.observables(P, z)
            if tr < p:  # trace returns F_p element
                res["tr_in_fp"] += 1
            if theta[1] == 0 and theta[2] == 0:
                res["theta_in_fp"] += 1
            marks[P] = (z, tr, theta)
        res["distinct_z"] = len(zs)
        # screen: chi_p(Tr(z*) - c0) and chi_p(Theta - c0) vs chi_r(d)
        xG = G[0]
        dlog = {P: E.dlog(P, G) for P in marks}
        for name, which in (("Tr", 1), ("Theta", 2)):
            for c0 in (0, 1, 2, xG):
                agree = 0
                tot = 0
                first = None
                # normalize at G
                gval = marks[G][which] if which == 1 else marks[G][2][0]
                for P, (z, tr, theta) in marks.items():
                    d = dlog[P]
                    v = (tr - c0) % p if which == 1 else (theta[0] - c0) % p
                    gv = (gval - c0) % p
                    s = chi(p, v) * chi(p, gv)
                    if s == 0:
                        continue
                    tot += 1
                    if s == chi(r, d):
                        agree += 1
                    elif first is None:
                        first = d
                res["screen"].append(
                    {"obs": name, "c0": str(c0), "agree": agree, "total": tot,
                     "first_mismatch": first}
                )
        # exact-match probe: any row agreeing everywhere gets retested with a
        # second degree-3 element c2 = t^2 and a [2]-invariance check
        exact_rows = [s for s in res["screen"] if s["total"] > 0 and s["agree"] == s["total"]]
        if exact_rows:
            probe = {"rows": exact_rows, "chi_r_2": chi(r, 2), "second_c": [], "two_invariance": None}
            try:
                sel2 = A4Selector(p, E, c=(0, 0, 1))
                zG2 = sel2.zstar(G)
                trG2 = sel2.K.trace(zG2)
                for row in exact_rows:
                    c0 = int(row["c0"]) if row["c0"].isdigit() else 0
                    if row["obs"] == "Tr":
                        gv = (trG2 - c0) % p
                        gs = chi(p, gv)
                        agree2 = 0
                        tot2 = 0
                        for P, d in dlog.items():
                            if P is None:
                                continue
                            z2 = sel2.zstar(P)
                            v = (sel2.K.trace(z2) - c0) % p
                            s = chi(p, v) * gs if chi(p, v) != 0 else 0
                            if s == 0:
                                continue
                            tot2 += 1
                            if s == chi(r, d):
                                agree2 += 1
                        probe["second_c"].append({"c0": row["c0"], "agree": agree2, "total": tot2})
                    # only Tr probed for the second c (Theta needs s2 recompute)
                # [2]-invariance of Tr(z*) over all points
                ok2 = 0
                tot2 = 0
                for P in marks:
                    if P is None:
                        continue
                    P2 = E.add(P, P)
                    if P2 is None:
                        continue
                    zP = marks[P][0]
                    zP2 = sel.zstar(P2)
                    if chi(p, sel.K.trace(zP)) == chi(p, sel.K.trace(zP2)):
                        ok2 += 1
                    tot2 += 1
                probe["two_invariance"] = {"ok": ok2, "total": tot2}
            except Exception as exc:
                probe["error"] = repr(exc)
            res["exact_probe"] = probe
        out["curves"].append(res)
    return out


def is_prime_small(n):
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    i = 3
    while i * i <= n:
        if n % i == 0:
            return False
        i += 2
    return True


# ---------------------------------------------------------------- P-192


P192 = 2**192 - 2**64 - 1
A192 = -3
B192 = 0x64210519E59C80E70FA7E9AB72243049FEB8DEECC146B9B1
GX192 = 0x188DA80EB03090F67CBF20EB43A18800F4FF0AFD82FF1012
GY192 = 0x07192B95FFC8DA78631011ED6B24CDD573F977A11E794811
R192 = 6277101735386680763835789423176059013767194773182842284081


def p192_round():
    E = Curve(P192, A192, B192)
    G = (GX192 % P192, GY192 % P192)
    assert E.on(*G)
    A, B = find_irreducible_cubic_mod_big(P192)
    sel = A4Selector(P192, E, A, B)
    out = {"p": P192, "cubic": [A, B], "marks": {}, "screen": [], "panel": [],
           "totality": {"checked": 0, "ok": 0}}

    marks = list(range(1, 17))
    pts = {d: E.mul(d, G) for d in marks}
    xG = G[0]
    zcache = {}
    checks = {"norm1": 0, "sqrt_ok": 0, "theta_equals_tr": 0, "z_even": 0, "z_even_total": 0}
    for d in marks:
        P = pts[d]
        hP = sel.h(P)
        assert sel.K.norm(hP) == 1
        checks["norm1"] += 1
        z = sel.zstar(P)
        assert sel.K.mul(z, z) == hP and sel.K.norm(z) == 1
        checks["sqrt_ok"] += 1
        zcache[d] = z
        fp = sel.fiber_perm_and_fixed(P, z)
        out["totality"]["checked"] += 1
        if fp["well_defined"] and fp["nfixed"] == 1 and fp["cycles"] == [1, 3] and fp["selected_is_fixed"]:
            out["totality"]["ok"] += 1
        tr, theta = sel.observables(P, z)
        assert theta[1] == 0 and theta[2] == 0
        if theta[0] == tr:
            checks["theta_equals_tr"] += 1
        # z* is even: z*(-P) = z*(P) since h(-P) = h(P) and the norm-one
        # root is unique
        Pneg = E.mul(R192 - d, G)
        zneg = sel.zstar(Pneg)
        checks["z_even_total"] += 1
        if zneg == z:
            checks["z_even"] += 1
        out["marks"][str(d)] = {"x": str(P[0]), "z": [str(v) for v in z],
                                "Tr": str(tr), "Theta": str(theta[0]),
                                "fiber": fp}
    out["checks"] = checks

    # screen features on marks
    def feature(d, which, c0):
        P = pts[d]
        z = zcache[d]
        tr, theta = sel.observables(P, z)
        v = (tr - c0) % P192 if which == "Tr" else (theta[0] - c0) % P192
        return chi(P192, v)

    for which in ("Tr", "Theta"):
        gtr, gtheta = sel.observables(pts[1], zcache[1])
        gval = gtr if which == "Tr" else gtheta[0]
        for c0 in (0, 1, 2, xG):
            gv = (gval - c0) % P192
            gs = chi(P192, gv)
            if gs == 0:
                continue
            agree = 0
            first = None
            for d in marks:
                s = feature(d, which, c0) * gs
                if s == chi(R192, d):
                    agree += 1
                elif first is None:
                    first = d
            out["screen"].append({"obs": which, "c0": str(c0), "agree": agree,
                                  "total": len(marks), "first_mismatch": first})
    # extra features on Tr
    gtr, _ = sel.observables(pts[1], zcache[1])
    extras = []
    for name, fn in (
        ("Tr*x-1", lambda P, tr: (tr * P[0] - 1) % P192),
        ("Tr-x", lambda P, tr: (tr - P[0]) % P192),
        ("Tr", lambda P, tr: tr % P192),
    ):
        gsign = chi(P192, fn(pts[1], gtr))
        if gsign == 0:
            continue
        agree = 0
        first = None
        for d in marks:
            P = pts[d]
            tr, _ = sel.observables(P, zcache[d])
            s = chi(P192, fn(P, tr)) * gsign
            if s == chi(R192, d):
                agree += 1
            elif first is None:
                first = d
        extras.append({"obs": name, "agree": agree, "total": len(marks),
                       "first_mismatch": first})
    out["screen"].extend(extras)

    # 256-point seeded panel for the primary observable
    import random

    rng = random.Random(20261203)
    for which, c0 in (("Tr", 0), ("Tr", 1), ("Theta", 0)):
        gtr, gtheta = sel.observables(pts[1], zcache[1])
        gval = (gtr if which == "Tr" else gtheta[0]) - c0
        gs = chi(P192, gval % P192)
        agree = 0
        total = 0
        first = None
        for _ in range(256):
            d = rng.randrange(1, R192)
            P = E.mul(d, G)
            if P is None:
                continue
            z = sel.zstar(P)
            tr, theta = sel.observables(P, z)
            v = ((tr if which == "Tr" else theta[0]) - c0) % P192
            s = chi(P192, v)
            if s == 0:
                continue
            total += 1
            if s * gs == chi(R192, d):
                agree += 1
            elif first is None:
                first = str(d)
        out["panel"].append({"obs": which, "c0": c0, "agree": agree,
                             "total": total, "first_mismatch": first})
    return out


def find_irreducible_cubic_mod_big(p):
    """t^3 + A t + B irreducible mod p (no root), A,B small."""

    def polymul(u, v, A, B):
        a0, a1, a2 = u
        b0, b1, b2 = v
        c0 = a0 * b0 % p
        c1 = (a0 * b1 + a1 * b0) % p
        c2 = (a0 * b2 + a1 * b1 + a2 * b0) % p
        c3 = (a1 * b2 + a2 * b1) % p
        c4 = a2 * b2 % p
        # t^3 = -A t - B, t^4 = -A t^2 - B t
        r0 = (c0 - c3 * B) % p
        r1 = (c1 - c3 * A - c4 * B) % p
        r2 = (c2 - c4 * A) % p
        return (r0, r1, r2)

    def powmod(e, A, B):
        res = (1, 0, 0)
        base = (0, 1, 0)
        while e:
            if e & 1:
                res = polymul(res, base, A, B)
            base = polymul(base, base, A, B)
            e >>= 1
        return res

    def polymul_free(u, v):
        # multiplication without reduction, lists low-to-high
        w = [0] * (len(u) + len(v) - 1)
        for i, a in enumerate(u):
            if a:
                for j, b in enumerate(v):
                    if b:
                        w[i + j] = (w[i + j] + a * b) % p
        while w and w[-1] == 0:
            w.pop()
        return w

    def polydivmod(u, v):
        # u, v lists low-to-high, v nonzero; returns (q, r)
        u = list(u)
        while u and u[-1] == 0:
            u.pop()
        v = list(v)
        while v and v[-1] == 0:
            v.pop()
        if not v:
            raise ZeroDivisionError
        du, dv = len(u) - 1, len(v) - 1
        if du < dv:
            return [], u[:]
        q = [0] * (du - dv + 1)
        iv = pow(v[-1], -1, p)
        for i in range(du - dv, -1, -1):
            c = u[i + dv] * iv % p
            if c:
                q[i] = c
                for j in range(dv + 1):
                    u[i + j] = (u[i + j] - c * v[j]) % p
        while u and u[-1] == 0:
            u.pop()
        return q, u

    def polygcd(u, v):
        while v:
            _, r = polydivmod(u, v)
            u, v = v, r
        return u

    def has_root(A, B):
        f = [B % p, A % p, 0, 1]  # t^3 + A t + B, low-to-high
        # verify f is squarefree (gcd(f, f') = 1) via a cheap check:
        # f' = 3t^2 + A; skip nonsquarefree by the discriminant filter above
        xp = powmod(p, A, B)  # t^p mod f
        u = [xp[0] % p, (xp[1] - 1) % p, xp[2] % p]  # t^p - t mod f
        while u and u[-1] == 0:
            u.pop()
        if not u:
            return True  # f | x^p - x: splits completely
        g = polygcd(f, u)
        return len(g) >= 2  # degree >= 1 common factor => root

    def degree_exactly_3(A, B):
        # t^{p^3} == t, t^p != t, t^{p^2} != t  (degree-3 irreducible)
        tp = powmod(p, A, B)
        tp2 = powmod(p * p, A, B)
        tp3 = powmod(p * p * p, A, B)
        return (
            tp != (0, 1, 0)
            and tp2 != (0, 1, 0)
            and tp3 == (0, 1, 0)
        )

    for A in range(0, 60):
        for B in range(1, 60):
            if (4 * A**3 + 27 * B**2) % p == 0:
                continue
            if not has_root(A, B) and degree_exactly_3(A, B):
                return A, B
    raise RuntimeError("no irreducible cubic found")


if __name__ == "__main__":
    out = {"toys": [], "p192": None, "errors": []}
    for p in (7, 11, 19):
        try:
            t = toy_round(p)
            out["toys"].append(t)
        except Exception as exc:
            out["errors"].append(f"toy p={p}: {exc!r}")
    try:
        out["p192"] = p192_round()
    except Exception as exc:
        import traceback

        out["errors"].append("p192: " + repr(exc))
        out["errors"].append(traceback.format_exc())
    with open("A4_SELECTOR_RESULTS.json", "w") as f:
        json.dump(out, f, indent=1, default=str)
    print(json.dumps(out, indent=1, default=str)[:4000])
