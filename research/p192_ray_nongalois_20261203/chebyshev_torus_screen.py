#!/usr/bin/env python3
"""Dihedral/Chebyshev (F_{p^2} torus) total selectors: controls + P-192 screen.

Construction (this round): the Chebyshev cover T_n(u) = h(P), n odd, with
h in F_p(E), realizes the census total-coset structures D_{2n} (in the
dihedral world) and C_n (in the heptagonal sub-covers).  Writing
    X = (h + sqrt(h^2 - 4))/2,  N_{F_{p^2}/F_p}(X) = 1,
the generic fiber consists of the n letters
    u_j = v zeta^j + v^{-1} zeta^{-j},  v^n = X,
and arithmetic Frobenius permutes the letters by j |-> -p j (mod n).  Hence
the fiber above a rational point has exactly one F_p-point iff
    gcd(n, p+1) = 1   (and, in the split case h^2-4 square, gcd(n, p-1) = 1),
i.e. iff gcd(n, p^2 - 1) = 1 -- the classical Dickson/Lidl-Niederreiter
permutation criterion for T_n on F_p.

Closed-form selector:
    split case (h^2-4 a square):   w = X^{n^{-1} mod (p-1)} in F_p,
    nonsplit case:                 v = X^{n^{-1} mod (p+1)} on the
                                   norm-one torus of F_{p^2},
    u*(P) = w + w^{-1}  (resp. v + v^p), the unique F_p-root of
    T_n(u) - h(P); the observable is the Lucas/XTR-type trace.

This script verifies at toy scale and on P-192:
  D1  exactly-one-root totality for valid n (gcd(n, p^2-1) = 1), full curve;
  D2  the closed form reproduces that root (T_n(u*) = h(P) asserted);
  D3  negative controls at the gcd boundary (n with gcd(n, p+1) > 1);
  S   screens chi_p(u*(P) - c) (and chi_{p^2}(v - c)) vs chi_r(d).

Deterministic; pure python3.  Scalar labels only in the harness.
"""

import json
from hashlib import sha256


# ---------------------------------------------------------------- Dickson polynomials


def chebyshev_mod(n, p):
    """Coefficients of the Dickson polynomial D_n(u, 1) mod p (satisfies
    D_n(w + w^{-1}) = w^n + w^{-n}), low-to-high list.
    D_0 = 2, D_1 = u, D_{k+1} = u D_k - D_{k-1}.
    (D_n(u) = 2 T_n(u/2); the permutation criterion is the classical
    Lidl-Niederreiter theorem for Dickson polynomials.)"""
    D0 = [2 % p]
    D1 = [0, 1]
    if n == 0:
        return D0
    if n == 1:
        return D1
    for _ in range(n - 1):
        t = [0] + [c % p for c in D1]
        Dn = [(t[i] if i < len(t) else 0) - (D0[i] if i < len(D0) else 0) for i in range(max(len(t), len(D0)))]
        Dn = [c % p for c in Dn]
        while Dn and Dn[-1] == 0:
            Dn.pop()
        D0, D1 = D1, Dn
    return D1


def cheb_eval(Tn, u, p):
    acc = 0
    for c in reversed(Tn):
        acc = (acc * u + c) % p
    return acc


# ---------------------------------------------------------------- F_{p^2}


class Fp2:
    """F_p[i]/(i^2 + 1), valid for p = 3 mod 4."""

    def __init__(self, p):
        assert p % 4 == 3
        self.p = p

    def mul(self, u, v):
        p = self.p
        a, b = u
        c, d = v
        return ((a * c - b * d) % p, (a * d + b * c) % p)

    def pow(self, u, e):
        r = (1, 0)
        base = u
        while e:
            if e & 1:
                r = self.mul(r, base)
            base = self.mul(base, base)
            e >>= 1
        return r

    def conj(self, u):
        return (u[0], (-u[1]) % self.p)

    def norm(self, u):
        return (u[0] * u[0] + u[1] * u[1]) % self.p

    def trace(self, u):
        return (2 * u[0]) % self.p

    def scal(self, u, k):
        return ((k * u[0]) % self.p, (k * u[1]) % self.p)


# ---------------------------------------------------------------- characters, sqrt


def chi(p, v):
    v %= p
    if v == 0:
        return 0
    return 1 if pow(v, (p - 1) // 2, p) == 1 else -1


def sqrt_fp(v, p):
    """Square root in F_p for p = 3 mod 4, v a QR (or 0)."""
    if v % p == 0:
        return 0
    r = pow(v, (p + 1) // 4, p)
    assert (r * r - v) % p == 0
    return r


# ---------------------------------------------------------------- curves (toy)


class Curve:
    def __init__(self, p, a, b):
        self.p = p
        self.a = a % p
        self.b = b % p

    def on(self, x, y):
        p = self.p
        return (y * y - (x**3 + self.a * x + self.b)) % p == 0

    def points(self):
        p = self.p
        sq = {}
        for y in range(p):
            sq.setdefault((y * y) % p, []).append(y)
        pts = [None]
        for x in range(p):
            rhs = (x**3 + self.a * x + self.b) % p
            for y in sq.get(rhs, []):
                pts.append((x, y))
        return pts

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
        N = self.order()
        for P in self.points():
            if P is None:
                continue
            if self.mul(N, P) is None:
                return P
        return None

    def dlog(self, Q, G):
        N = self.order()
        cur = None
        for d in range(1, N):
            cur = self.add(cur, G) if cur is not None else G
            if cur == Q:
                return d
        return None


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


# ---------------------------------------------------------------- selector


def ustar(hv, n, p, Tn=None):
    """The unique F_p root of D_n(u) = hv, for gcd(n, p^2-1) = 1.
    Returns (u, case)."""
    if Tn is None:
        Tn = chebyshev_mod(n, p)
    d = (hv * hv - 4) % p
    if d == 0:
        return None, "degenerate"
    import math

    inv2 = pow(2, -1, p)
    if chi(p, d) == 1:
        if math.gcd(n, p - 1) != 1:
            return None, "invalid_gcd_split"
        s = sqrt_fp(d, p)
        X = (hv + s) * inv2 % p
        e = pow(n, -1, p - 1)
        w = pow(X, e, p)
        u = (w + pow(w, -1, p)) % p
        case = "split"
    else:
        if math.gcd(n, p + 1) != 1:
            return None, "invalid_gcd_nonsplit"
        s = sqrt_fp((-d) % p, p)  # sqrt(h^2-4) = i*s with s^2 = 4 - h^2
        K = Fp2(p)
        X = ((hv * inv2) % p, (s * inv2) % p)
        assert K.norm(X) == 1
        e = pow(n, -1, p + 1)
        v = K.pow(X, e)
        assert K.norm(v) == 1
        u = K.trace(v)
        case = "nonsplit"
    assert cheb_eval(Tn, u, p) == hv % p, "closed form failed"
    return u, case


def root_count_poly(Tn, hv, p):
    """# roots in F_p of T_n(u) - hv, by brute force (toy only)."""
    return sum(1 for u in range(p) if cheb_eval(Tn, u, p) == hv % p)


# ---------------------------------------------------------------- toy round


def toy_round(p, n_list):
    out = {"p": p, "curves": []}
    curves = []
    for a in range(0, p):
        for b in range(1, p):
            if (4 * a**3 + 27 * b**2) % p == 0:
                continue
            E = Curve(p, a, b)
            N = E.order()
            if is_prime_small(N) and N >= 7:
                curves.append(E)
        if len(curves) >= 2:
            break
    for E in curves[:2]:
        r = E.order()
        G = E.generator()
        res = {"curve": [E.a, E.b], "r": r, "n": {}}
        dlog = {P: E.dlog(P, G) for P in E.points() if P is not None}
        for n in n_list:
            Tn = chebyshev_mod(n, p)
            hist = {}
            closed_form_ok = 0
            degenerate = 0
            unique_roots = 0
            invalid = 0
            screen = {}
            gu, gcase = ustar(G[0], n, p, Tn)
            for P in E.points():
                if P is None:
                    continue
                hv = P[0]
                cnt = root_count_poly(Tn, hv, p)
                hist[cnt] = hist.get(cnt, 0) + 1
                u, case = ustar(hv, n, p, Tn)
                if case in ("degenerate", "invalid_gcd_split", "invalid_gcd_nonsplit"):
                    if case.startswith("invalid"):
                        invalid += 1
                    else:
                        degenerate += 1
                    continue
                closed_form_ok += 1
                if cnt == 1:
                    unique_roots += 1
                # screen chi_p(u* - c0) for c0 = 0, 1
                for c0 in (0, 1):
                    d = dlog[P]
                    if gu is None:
                        continue
                    s = chi(p, (u - c0) % p) * chi(p, (gu - c0) % p)
                    key = (c0)
                    agree, tot = screen.get(key, (0, 0))
                    if s != 0:
                        tot += 1
                        if s == chi(r, d):
                            agree += 1
                    screen[key] = (agree, tot)
            res["n"][str(n)] = {
                "gcd_n_p_minus_1": __import__("math").gcd(n, p - 1),
                "gcd_n_p_plus_1": __import__("math").gcd(n, p + 1),
                "root_count_histogram": {str(k): v for k, v in hist.items()},
                "closed_form_ok": closed_form_ok,
                "degenerate": degenerate,
                "invalid_gcd_points": invalid,
                "unique_root_points": unique_roots,
                "screen_c0_agree_total": {str(k): list(v) for k, v in screen.items()},
            }
        out["curves"].append(res)
    return out


# ---------------------------------------------------------------- P-192


P192 = 2**192 - 2**64 - 1
A192 = -3
B192 = 0x64210519E59C80E70FA7E9AB72243049FEB8DEECC146B9B1
GX192 = 0x188DA80EB03090F67CBF20EB43A18800F4FF0AFD82FF1012
GY192 = 0x07192B95FFC8DA78631011ED6B24CDD573F977A11E794811
R192 = 6277101735386680763835789423176059013767194773182842284081


class CurveBig:
    def __init__(self, p, a, b):
        self.p = p
        self.a = a % p
        self.b = b % p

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


def poly_gcd_count_roots(Tn, hv, p):
    """deg gcd(u^p - u, T_n(u) - hv) = # F_p roots (squarefree generic)."""
    # f = Tn - hv
    f = [(c - (hv if i == 0 else 0)) % p for i, c in enumerate(Tn)]
    while f and f[-1] == 0:
        f.pop()
    if not f:
        return n if False else None

    def polymul_mod(g, h, f, p):
        # (g*h) mod f; g, h, f low-to-high lists
        res = [0] * (len(g) + len(h) - 1)
        for i, a in enumerate(g):
            if a:
                for j, b in enumerate(h):
                    if b:
                        res[i + j] = (res[i + j] + a * b) % p
        return polyrem(res, f, p)

    def polyrem(g, f, p):
        g = list(g)
        df = len(f) - 1
        lead = f[-1]
        il = pow(lead, -1, p)
        while True:
            while g and g[-1] == 0:
                g.pop()
            dg = len(g) - 1
            if dg < df:
                return g
            c = g[-1] * il % p
            for j in range(df + 1):
                g[dg - df + j] = (g[dg - df + j] - c * f[j]) % p

    def powmod_x(e, f, p):
        # x^e mod f
        res = [1] if len(f) > 1 else [0]
        base = [0, 1] if len(f) > 1 else [0]
        if len(f) <= 2:
            return [0]
        while e:
            if e & 1:
                res = polymul_mod(res, base, f, p)
            base = polymul_mod(base, base, f, p)
            e >>= 1
        return res

    xp = powmod_x(p, f, p)  # u^p mod f
    g = list(xp)
    while len(g) < 2:
        g.append(0)
    g[1] = (g[1] - 1) % p  # u^p - u mod f (full polynomial, not truncated)
    while g and g[-1] == 0:
        g.pop()
    if not g:
        return len(f) - 1  # f divides u^p - u: all roots rational
    # gcd(f, g)
    a, b = f, g
    while b:
        b2 = polyrem(a, b, p)
        a, b = b, b2
    while a and a[-1] == 0:
        a.pop()
    return len(a) - 1 if a else 0


def p192_round():
    import math
    import random

    E = CurveBig(P192, A192, B192)
    G = (GX192 % P192, GY192 % P192)
    xG = G[0]
    out = {
        "p": P192,
        "valid_n_le_99": [n for n in range(3, 100, 2) if math.gcd(n, P192 - 1) == 1 and math.gcd(n, P192 + 1) == 1],
        "marks": {},
        "totality": {},
        "screen": [],
        "panel": [],
        "errors": [],
    }

    marks = list(range(1, 17))
    pts = {d: E.mul(d, G) for d in marks}

    def hs():
        return {
            "x": lambda P: P[0],
            "x-xG": lambda P: (P[0] - xG) % P192,
            "y": lambda P: P[1],
        }

    hmap = hs()

    # totality + closed form at marks for the first three valid n
    for n in out["valid_n_le_99"][:3]:
        Tn = chebyshev_mod(n, P192)
        ok = 0
        checked = 0
        cases = {}
        for d in marks:
            for hname, h in hmap.items():
                hv = h(pts[d])
                u, case = ustar(hv, n, P192, Tn)
                cases[case] = cases.get(case, 0) + 1
                checked += 1
                if case == "degenerate":
                    continue
                cnt = poly_gcd_count_roots(Tn, hv, P192)
                if cnt == 1:
                    ok += 1
        out["totality"][str(n)] = {"checked": checked, "exactly_one_root": ok, "cases": cases}

    # negative control: n = 3 (3 | p+1) and n = 5 (5 | p+1) root-count histogram
    for n in (3, 5):
        Tn = chebyshev_mod(n, P192)
        hist = {}
        for d in marks:
            hv = pts[d][0]
            cnt = poly_gcd_count_roots(Tn, hv, P192)
            hist[str(cnt)] = hist.get(str(cnt), 0) + 1
        out[f"negative_n{n}"] = {"gcd_n_p_plus_1": math.gcd(n, P192 + 1), "root_count_histogram": hist}

    # screen: chi_p(u* - c0) vs chi_r(d), marks 1..16
    def feature(d, n, hname, c0):
        Tn = chebyshev_mod(n, P192)
        hv = hmap[hname](pts[d])
        u, case = ustar(hv, n, P192, Tn)
        if case == "degenerate":
            return None
        return chi(P192, (u - c0) % P192)

    for n in out["valid_n_le_99"][:3]:
        for hname in ("x", "x-xG", "y"):
            Tn = chebyshev_mod(n, P192)
            gval = hmap[hname](pts[1])
            gu, gcase = ustar(gval, n, P192, Tn)
            if gcase == "degenerate":
                continue
            for c0 in (0, 1, 2, xG):
                gs = chi(P192, (gu - c0) % P192)
                if gs == 0:
                    continue
                agree = 0
                scored = 0
                first = None
                for d in marks:
                    s = feature(d, n, hname, c0)
                    if s is None or s == 0:
                        continue
                    scored += 1
                    if s * gs == chi(R192, d):
                        agree += 1
                    elif first is None:
                        first = d
                out["screen"].append(
                    {"n": n, "h": hname, "c0": str(c0), "agree": agree,
                     "scored": scored, "first_mismatch": first}
                )

    # chi_{p^2}(v - c) rows for n = 7, h = x: v = the torus element
    n0 = out["valid_n_le_99"][0]
    Tn0 = chebyshev_mod(n0, P192)
    K = Fp2(P192)

    def vstar(hv, n, p, Tn):
        d = (hv * hv - 4) % p
        if d == 0:
            return None
        inv2 = pow(2, -1, p)
        if chi(p, d) == 1:
            s = sqrt_fp(d, p)
            X = (hv + s) * inv2 % p
            e = pow(n, -1, p - 1)
            w = pow(X, e, p)
            return ("fp", w)
        s = sqrt_fp((-d) % p, p)
        X = ((hv * inv2) % p, (s * inv2) % p)
        e = pow(n, -1, p + 1)
        vv = K.pow(X, e)
        return ("fp2", vv)

    for c2 in ((0, 0), (1, 0), (xG % P192, 0)):
        gv = vstar(hmap["x"](pts[1]), n0, P192, Tn0)
        def chip2(w, c):
            # chi_{F_{p^2}}(w - c) = chi_p(N(w - c))
            if w[0] == "fp":
                val = ((w[1] - c[0]) % P192, (-c[1]) % P192)
            else:
                val = ((w[1][0] - c[0]) % P192, (w[1][1] - c[1]) % P192)
            return chi(P192, K.norm(val))
        gs = chip2(gv, c2)
        if gs == 0:
            continue
        agree = 0
        scored = 0
        first = None
        for d in marks:
            v = vstar(hmap["x"](pts[d]), n0, P192, Tn0)
            if v is None:
                continue
            s = chip2(v, c2)
            if s == 0:
                continue
            scored += 1
            if s * gs == chi(R192, d):
                agree += 1
            elif first is None:
                first = d
        out["screen"].append(
            {"n": n0, "h": "x", "obs": f"chi_p2(v-c) c=({c2[0]},{c2[1]})",
             "agree": agree, "scored": scored, "first_mismatch": first}
        )

    # 256-point seeded panels
    rng = random.Random(20261203)
    for n, hname, c0 in ((n0, "x", 0), (n0, "x", 1), (out["valid_n_le_99"][1], "x", 0)):
        Tn = chebyshev_mod(n, P192)
        gval = hmap[hname](pts[1])
        gu, _ = ustar(gval, n, P192, Tn)
        gs = chi(P192, (gu - c0) % P192)
        agree = 0
        total = 0
        first = None
        for _ in range(256):
            d = rng.randrange(1, R192)
            P = E.mul(d, G)
            if P is None:
                continue
            hv = hmap[hname](P)
            u, case = ustar(hv, n, P192, Tn)
            if case == "degenerate":
                continue
            s = chi(P192, (u - c0) % P192)
            if s == 0:
                continue
            total += 1
            if s * gs == chi(R192, d):
                agree += 1
            elif first is None:
                first = str(d)
        out["panel"].append({"n": n, "h": hname, "c0": c0, "agree": agree,
                             "total": total, "first_mismatch": first})
    return out


if __name__ == "__main__":
    out = {"toys": [], "p192": None, "errors": [], "selftest": {}}
    # self-test: the gcd root counter against brute force at p = 19
    try:
        for n in (3, 5, 7):
            Tn = chebyshev_mod(n, 19)
            ok = True
            for hv in range(19):
                if (hv * hv - 4) % 19 == 0:
                    continue
                a = poly_gcd_count_roots(Tn, hv, 19)
                b = root_count_poly(Tn, hv, 19)
                if a != b:
                    ok = False
                    out["selftest"].setdefault("mismatches", []).append([n, hv, a, b])
            out["selftest"][f"n{n}"] = ok
    except Exception as exc:
        out["errors"].append(f"selftest: {exc!r}")
    # toys: p=19 valid n=7 (gcd(7,20)=1), negative n=5 (gcd(5,18)?=1 split-only), n=2;
    #       p=23 valid n=7 (gcd(7,24)=1), negative n=2 (gcd(2,24)=2)
    try:
        out["toys"].append(toy_round(19, [7, 5, 2]))
    except Exception as exc:
        out["errors"].append(f"toy p=19: {exc!r}")
    try:
        out["toys"].append(toy_round(23, [7, 2]))
    except Exception as exc:
        out["errors"].append(f"toy p=23: {exc!r}")
    try:
        out["p192"] = p192_round()
    except Exception as exc:
        import traceback

        out["errors"].append("p192: " + repr(exc))
        out["errors"].append(traceback.format_exc()[-2000:])
    with open("CHEBYSHEV_TORUS_RESULTS.json", "w") as f:
        json.dump(out, f, indent=1, default=str)
    print(json.dumps({"errors": out["errors"], "selftest": out["selftest"], "toys": out["toys"], "p192_summary": {k: v for k, v in (out["p192"] or {}).items() if k in ("valid_n_le_99", "totality", "negative_n3", "negative_n5", "screen", "panel")}}, indent=1, default=str)[:5000])
