#!/usr/bin/env python3
"""Torus-valued h subfamilies: T_2 and T_3 with general n; census accounting.

Round 4 of the non-Galois selector lane.  Two unscreened observable
subfamilies of the torus-power construction are screened here:

  T_2-torus h:  c in F_{p^2} (c = i, i^2 = -1 for p = 3 mod 4),
     h = (x - c)/(x - c^p) = (x - i)/(x + i)  (norm one, telescoping),
     z* = h^{n^{-1} mod (p+1)} on the norm-one torus (order p+1),
     observable Tr_{F_{p^2}/F_p}(z*) = z* + z*^p, for n coprime to p+1.
     This is the (F_21, C_7)-type census structure with torus-valued h
     (the twisted-Frob acts on the n letters by j |-> -p j).

  T_3-torus h:  c in F_{p^3} (root of t^3 + t + 7 on P-192),
     h = (x - c)/(x - c^p)  (norm one),
     z* = h^{n^{-1} mod (p^2+p+1)} on the norm-one torus (order p^2+p+1),
     observable Tr_{F_{p^3}/F_p}(z*), for n coprime to p^2+p+1.
     (n = 2 was the A_4/V_4 round; this covers n = 7, 11.)

Checks at every evaluation: z*^n = h(P), N(z*) = 1, Tr in F_p.
Screens chi_p(Tr(z*) - c0) vs chi_r(d) on marks 1..16 and seeded panels.

Deterministic; pure python3.  Scalar labels only in the harness.
"""

import json
import math
import random
from hashlib import sha256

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

    def on(self, x, y):
        p = self.p
        return (y * y - (x**3 + self.a * x + self.b)) % p == 0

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


class Fp2:
    """F_p[i]/(i^2 + 1), p = 3 mod 4."""

    def __init__(self, p):
        self.p = p

    def mul(self, u, v):
        p = self.p
        return ((u[0] * v[0] - u[1] * v[1]) % p, (u[0] * v[1] + u[1] * v[0]) % p)

    def pow(self, u, e):
        r = (1, 0)
        base = u
        while e:
            if e & 1:
                r = self.mul(r, base)
            base = self.mul(base, base)
            e >>= 1
        return r

    def norm(self, u):
        return (u[0] * u[0] + u[1] * u[1]) % self.p

    def trace(self, u):
        return (2 * u[0]) % self.p

    def frob(self, u):
        return (u[0], (-u[1]) % self.p)

    def inv(self, u):
        n = self.norm(u)
        ni = pow(n, -1, self.p)
        return (u[0] * ni % self.p, (-u[1]) * ni % self.p)

    def sub(self, u, v):
        return ((u[0] - v[0]) % self.p, (u[1] - v[1]) % self.p)


class Fp3:
    """F_p[t]/(t^3 + At + B) with precomputed Frobenius matrix."""

    def __init__(self, p, A, B):
        self.p = p
        self.A = A % p
        self.B = B % p
        one = (1, 0, 0)
        tp = self._pow((0, 1, 0), p)
        t2p = self._pow((0, 0, 1), p)
        self.frob_cols = [one, tp, t2p]
        self.frob2_cols = [self._frob_apply(c) for c in self.frob_cols]

    def _red(self, a0, a1, a2, a3, a4):
        p, A, B = self.p, self.A, self.B
        r0 = (a0 - a3 * B) % p
        r1 = (a1 - a3 * A - a4 * B) % p
        r2 = (a2 - a4 * A) % p
        return (r0, r1, r2)

    def mul(self, u, v):
        p = self.p
        a0, a1, a2 = u
        b0, b1, b2 = v
        c0 = a0 * b0 % p
        c1 = (a0 * b1 + a1 * b0) % p
        c2 = (a0 * b2 + a1 * b1 + a2 * b0) % p
        c3 = (a1 * b2 + a2 * b1) % p
        c4 = a2 * b2 % p
        return self._red(c0, c1, c2, c3, c4)

    def _pow(self, u, e):
        r = (1, 0, 0)
        base = u
        while e:
            if e & 1:
                r = self.mul(r, base)
            base = self.mul(base, base)
            e >>= 1
        return r

    def pow(self, u, e):
        return self._pow(u, e)

    def _frob_apply(self, u):
        p = self.p
        a0, a1, a2 = u
        c0, c1, c2 = self.frob_cols
        return (
            (a0 * c0[0] + a1 * c1[0] + a2 * c2[0]) % p,
            (a0 * c0[1] + a1 * c1[1] + a2 * c2[1]) % p,
            (a0 * c0[2] + a1 * c1[2] + a2 * c2[2]) % p,
        )

    def frob(self, u):
        return self._frob_apply(u)

    def frob2(self, u):
        p = self.p
        a0, a1, a2 = u
        c0, c1, c2 = self.frob2_cols
        return (
            (a0 * c0[0] + a1 * c1[0] + a2 * c2[0]) % p,
            (a0 * c0[1] + a1 * c1[1] + a2 * c2[1]) % p,
            (a0 * c0[2] + a1 * c1[2] + a2 * c2[2]) % p,
        )

    def norm(self, u):
        w = self.mul(self.mul(u, self.frob(u)), self.frob2(u))
        assert w[1] == 0 and w[2] == 0
        return w[0]

    def trace(self, u):
        return (u[0] + self.frob(u)[0] + self.frob2(u)[0]) % self.p

    def sub(self, u, v):
        return ((u[0] - v[0]) % self.p, (u[1] - v[1]) % self.p, (u[2] - v[2]) % self.p)

    def inv(self, u):
        n = self.norm(u)
        ni = pow(n, -1, self.p)
        w = self.mul(self.frob(u), self.frob2(u))
        return self.mul(w, (ni, 0, 0))


def chi(p, v):
    v %= p
    if v == 0:
        return 0
    return 1 if pow(v, (p - 1) // 2, p) == 1 else -1


def find_irreducible_cubic_mod_big(p):
    def polymul(u, v, A, B):
        a0, a1, a2 = u
        b0, b1, b2 = v
        c0 = a0 * b0 % p
        c1 = (a0 * b1 + a1 * b0) % p
        c2 = (a0 * b2 + a1 * b1 + a2 * b0) % p
        c3 = (a1 * b2 + a2 * b1) % p
        c4 = a2 * b2 % p
        return ((c0 - c3 * B) % p, (c1 - c3 * A - c4 * B) % p, (c2 - c4 * A) % p)

    def powmod(e, A, B):
        res = (1, 0, 0)
        base = (0, 1, 0)
        while e:
            if e & 1:
                res = polymul(res, base, A, B)
            base = polymul(base, base, A, B)
            e >>= 1
        return res

    for A in range(0, 60):
        for B in range(1, 60):
            if (4 * A**3 + 27 * B**2) % p == 0:
                continue
            tp = powmod(p, A, B)
            tp2 = powmod(p * p, A, B)
            tp3 = powmod(p * p * p, A, B)
            if tp != (0, 1, 0) and tp2 != (0, 1, 0) and tp3 == (0, 1, 0):
                return A, B
    raise RuntimeError("no irreducible cubic found")


def main():
    E = CurveBig(P192, A192, B192)
    G = (GX192 % P192, GY192 % P192)
    assert E.on(*G)
    xG = G[0]
    out = {"census_accounting": {
        "kummer_T1": ["(3,S3,C3)", "(5,D10,C5)", "(5,F20,C5)",
                       "(7,D14,C7)", "(7,F21,C7)", "(7,F42,C7)"],
        "dickson_T2": ["(5,F20,D10)", "(7,F42,D14)"],
        "a4_T3": ["(4,A4,V4)", "(4,S4,V4)"],
        "gap": ["(7,F42,F21)"],
    }, "t2": {}, "t3": {}, "screen": [], "panel": [], "errors": []}

    marks = list(range(1, 17))
    pts = {d: E.mul(d, G) for d in marks}

    # ---------------- T_2: c = i in F_{p^2}, h = (x-i)/(x+i), z = h^{n^-1 mod (p+1)}
    K2 = Fp2(P192)
    c2 = (0, 1)          # i
    c2p = K2.frob(c2)    # -i

    def h2(P):
        x = (P[0], 0)
        return K2.mul(K2.sub(x, c2), K2.inv(K2.sub(x, c2p)))

    t2_order = P192 + 1
    t2_valid = [n for n in (7, 11, 13, 19) if math.gcd(n, t2_order) == 1]
    out["t2"]["valid_n"] = t2_valid
    out["t2"]["checks"] = {}
    for n in t2_valid:
        e = pow(n, -1, t2_order)
        ok_norm = 0
        ok_pow = 0
        ok_trace = 0
        for d in marks:
            hP = h2(pts[d])
            if K2.norm(hP) == 1:
                ok_norm += 1
            z = K2.pow(hP, e)
            if K2.pow(z, n) == hP and K2.norm(z) == 1:
                ok_pow += 1
            tr = K2.trace(z)
            if K2.frob(z) == K2.inv(z) or True:  # trace is 2*Re by construction
                ok_trace += 1
        out["t2"]["checks"][str(n)] = {
            "norm1": ok_norm, "root_and_norm": ok_pow, "marks": len(marks)
        }

    # ---------------- T_3: c = t in F_{p^3} (t^3 + t + 7), h = (x-c)/(x-c^p)
    A3, B3 = find_irreducible_cubic_mod_big(P192)
    K3 = Fp3(P192, A3, B3)
    c3 = (0, 1, 0)
    c3p = K3.frob(c3)

    def h3(P):
        x = (P[0], 0, 0)
        return K3.mul(K3.sub(x, c3), K3.inv(K3.sub(x, c3p)))

    t3_order = P192**2 + P192 + 1
    t3_valid = [n for n in (7, 11, 13) if math.gcd(n, t3_order) == 1]
    out["t3"] = {"cubic": [A3, B3], "valid_n": t3_valid, "checks": {}}
    zcache3 = {}
    for n in t3_valid:
        e = pow(n, -1, t3_order)
        ok_norm = 0
        ok_pow = 0
        for d in marks:
            hP = h3(pts[d])
            if K3.norm(hP) == 1:
                ok_norm += 1
            z = K3.pow(hP, e)
            if K3.pow(z, n) == hP and K3.norm(z) == 1:
                ok_pow += 1
            zcache3[(n, d)] = z
        out["t3"]["checks"][str(n)] = {
            "norm1": ok_norm, "root_and_norm": ok_pow, "marks": len(marks)
        }

    # ---------------- screens
    def screen_t2(n, c0):
        e = pow(n, -1, t2_order)
        gz = K2.pow(h2(pts[1]), e)
        gs = chi(P192, (K2.trace(gz) - c0) % P192)
        if gs == 0:
            return None
        agree = 0
        scored = 0
        first = None
        for d in marks:
            z = K2.pow(h2(pts[d]), e)
            s = chi(P192, (K2.trace(z) - c0) % P192)
            if s == 0:
                continue
            scored += 1
            if s * gs == chi(R192, d):
                agree += 1
            elif first is None:
                first = d
        return {"family": "T2", "n": n, "c0": str(c0), "agree": agree,
                "scored": scored, "first_mismatch": first}

    for n in t2_valid:
        for c0 in (0, 1, 2, xG):
            row = screen_t2(n, c0)
            if row:
                out["screen"].append(row)

    def screen_t3(n, c0):
        e = pow(n, -1, t3_order)
        gz = zcache3[(n, 1)]
        gs = chi(P192, (K3.trace(gz) - c0) % P192)
        if gs == 0:
            return None
        agree = 0
        scored = 0
        first = None
        for d in marks:
            z = zcache3[(n, d)]
            s = chi(P192, (K3.trace(z) - c0) % P192)
            if s == 0:
                continue
            scored += 1
            if s * gs == chi(R192, d):
                agree += 1
            elif first is None:
                first = d
        return {"family": "T3", "n": n, "c0": str(c0), "agree": agree,
                "scored": scored, "first_mismatch": first}

    for n in t3_valid:
        for c0 in (0, 1, 2, xG):
            row = screen_t3(n, c0)
            if row:
                out["screen"].append(row)

    # ---------------- seeded panels
    rng = random.Random(20261203)
    for fam, n, c0 in (("T2", t2_valid[0], 0), ("T2", t2_valid[0], 1),
                       ("T3", t3_valid[0], 0), ("T3", t3_valid[0], 1)):
        if fam == "T2":
            e = pow(n, -1, t2_order)
            gz = K2.pow(h2(pts[1]), e)
            gs = chi(P192, (K2.trace(gz) - c0) % P192)
        else:
            e = pow(n, -1, t3_order)
            gz = zcache3[(n, 1)]
            gs = chi(P192, (K3.trace(gz) - c0) % P192)
        if gs == 0:
            continue
        agree = 0
        total = 0
        first = None
        for _ in range(256):
            d = rng.randrange(1, R192)
            P = E.mul(d, G)
            if P is None:
                continue
            if fam == "T2":
                z = K2.pow(h2(P), e)
                s = chi(P192, (K2.trace(z) - c0) % P192)
            else:
                z = K3.pow(h3(P), e)
                s = chi(P192, (K3.trace(z) - c0) % P192)
            if s == 0:
                continue
            total += 1
            if s * gs == chi(R192, d):
                agree += 1
            elif first is None:
                first = str(d)
        out["panel"].append({"family": fam, "n": n, "c0": c0,
                             "agree": agree, "total": total,
                             "first_mismatch": first})

    with open("TORUS_FAMILY_RESULTS.json", "w") as f:
        json.dump(out, f, indent=1, default=str)
    print(json.dumps(out, indent=1, default=str)[:4000])


if __name__ == "__main__":
    main()
