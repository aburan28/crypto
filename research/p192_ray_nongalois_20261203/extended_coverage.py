#!/usr/bin/env python3
"""Extended coverage sweep for the torus-power families on P-192.

The lane's remaining caveat is coverage: the unit-exponent (T_1) family
was screened at the first eight valid degrees only, and the torus-valued-h
subfamilies at one parameter each.  This sweep extends:

  T_1:  ALL odd n <= 150 with gcd(n, p-1) = 1, h in {x, x-xG, y, 3x^2-3,
        x^2}, c in {0, 1, 2, xG}  -- chi_p(h^e - c), e = n^{-1} mod (p-1)
  T_2 (torus-valued h): c in {i, 2i, 1+i, 3i} (degree 2), n in {7, 11, 13},
        z* = h^{n^{-1} mod (p+1)}, Tr(z*), c0 in {0, 1, 2}
  T_3 (torus-valued h): c in {t, t^2, 1+t, 1+t+t^2} (degree 3),
        n in {2, 7, 11, 13}, z* = h^{n^{-1} mod (p^2+p+1)}, Tr(z*),
        c0 in {0, 1, 2}
  composite: chi_p(h1^{e1} - h2^{e2}) for (h1, h2) in {x, y}^2,
        n in {3, 5}

Every row is scored on the 16 public marks with a nonzero normalizer; the
top rows by agreement get 512-point seeded panels.  The output includes
the expected-extreme analysis: for M independent Binomial(16, 1/2) rows,
the probability of at least one row reaching k agreements, so that
"best 14/16" is interpreted against the noise floor.

Deterministic; pure python3, reuses the field classes from
torus_family_screen.py.  Writes EXTENDED_COVERAGE_RESULTS.json.
"""

import json
import math
import random
import sys
import os

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from torus_family_screen import (  # noqa: E402
    P192, A192, B192, GX192, GY192, R192,
    CurveBig, Fp2, Fp3, chi, find_irreducible_cubic_mod_big,
)


def main():
    E = CurveBig(P192, A192, B192)
    G = (GX192 % P192, GY192 % P192)
    xG = G[0]
    marks = list(range(1, 17))
    pts = {d: E.mul(d, G) for d in marks}
    out = {"t1": {}, "t2": {}, "t3": {}, "composite": [],
           "screen": [], "panels": [], "errors": []}

    hs = {
        "x": lambda P: P[0],
        "x-xG": lambda P: (P[0] - xG) % P192,
        "y": lambda P: P[1],
        "3x^2-3": lambda P: (3 * P[0] * P[0] - 3) % P192,
        "x^2": lambda P: (P[0] * P[0]) % P192,
    }

    def score(vals_by_d, c0):
        """vals_by_d: dict d -> value; returns (agree, scored, first)."""
        # normalizer: first mark with nonzero feature value
        d0 = None
        gs = None
        for d in sorted(vals_by_d):
            v = (vals_by_d[d] - c0) % P192
            s = chi(P192, v)
            if s != 0:
                d0 = d
                gs = s
                break
        if gs is None:
            return None
        agree = 0
        scored = 0
        first = None
        for d, val in vals_by_d.items():
            v = (val - c0) % P192
            s = chi(P192, v)
            if s == 0:
                continue
            scored += 1
            if s * gs == chi(R192, d):
                agree += 1
            elif first is None:
                first = d
        return {"agree": agree, "scored": scored, "first_mismatch": first,
                "normalizer_mark": d0}

    # ---------------- T_1: all valid n <= 150
    n_list = [n for n in range(3, 151, 2) if math.gcd(n, P192 - 1) == 1]
    out["t1"]["valid_n_count"] = len(n_list)
    out["t1"]["valid_n"] = n_list
    t1_rows = []
    for n in n_list:
        e = pow(n, -1, P192 - 1)
        for hname, h in hs.items():
            base = {d: h(pts[d]) for d in marks}
            for c0 in (0, 1, 2, xG):
                r = score(base, 0)  # placeholder to keep structure
                # values: h^e per mark (precompute)
                vals = {d: pow(base[d], e, P192) if base[d] != 0 else 0 for d in marks}
                r = score(vals, c0)
                if r is None:
                    continue
                r.update({"family": "T1", "n": n, "h": hname, "c0": str(c0)})
                t1_rows.append(r)
    out["screen"].extend(t1_rows)

    # ---------------- T_2 torus-valued h: c in F_{p^2}, degree 2
    K2 = Fp2(P192)

    def h2_of(P, c, cp):
        x = (P[0], 0)
        num = K2.sub(x, c)
        den = K2.sub(x, cp)
        return K2.mul(num, K2.inv(den))

    t2_cs = {
        "i": ((0, 1),),
        "2i": ((0, 2),),
        "1+i": ((1, 1),),
        "3i": ((0, 3),),
    }
    t2_order = P192 + 1
    t2_rows = []
    for cname, (c,) in t2_cs.items():
        cp = K2.frob(c)
        for n in (7, 11, 13):
            if math.gcd(n, t2_order) != 1:
                continue
            e = pow(n, -1, t2_order)
            vals = {}
            for d in marks:
                hP = h2_of(pts[d], c, cp)
                z = K2.pow(hP, e)
                vals[d] = K2.trace(z)
            for c0 in (0, 1, 2):
                r = score(vals, c0)
                if r is None:
                    continue
                r.update({"family": "T2", "c": cname, "n": n, "c0": str(c0)})
                t2_rows.append(r)
    out["screen"].extend(t2_rows)

    # ---------------- T_3 torus-valued h: c in F_{p^3}, degree 3
    A3, B3 = find_irreducible_cubic_mod_big(P192)
    K3 = Fp3(P192, A3, B3)
    t3_gen = (0, 1, 0)  # t

    def t3_deg3(el):
        # degree 3 over F_p iff not in F_p and not in F_{p^2}: check via
        # frob/frob2 (element in F_{p^2} iff frob2 = id)
        return not (el[1] == 0 and el[2] == 0) and K3.frob2(el) != el

    t3_cs = {}
    for cname, el in (("t", t3_gen),
                      ("t^2", (0, 0, 1)),
                      ("1+t", (1, 1, 0)),
                      ("1+t+t^2", (1, 1, 1))):
        if t3_deg3(el):
            t3_cs[cname] = el
    out["t3"]["cs"] = list(t3_cs.keys())
    t3_order = P192**2 + P192 + 1
    t3_rows = []
    for cname, c in t3_cs.items():
        cp = K3.frob(c)
        for n in (2, 7, 11, 13):
            if math.gcd(n, t3_order) != 1:
                continue
            e = pow(n, -1, t3_order)
            vals = {}
            for d in marks:
                x = (pts[d][0], 0, 0)
                hP = K3.mul(K3.sub(x, c), K3.inv(K3.sub(x, cp)))
                z = K3.pow(hP, e)
                vals[d] = K3.trace(z)
            for c0 in (0, 1, 2):
                r = score(vals, c0)
                if r is None:
                    continue
                r.update({"family": "T3", "c": cname, "n": n, "c0": str(c0)})
                t3_rows.append(r)
    out["screen"].extend(t3_rows)

    # ---------------- composite T_1: chi_p(h1^e1 - h2^e2)
    comp_rows = []
    for n in (3, 5):
        e = pow(n, -1, P192 - 1)
        for h1 in ("x", "y"):
            for h2 in ("x", "y"):
                if h1 == h2:
                    continue
                vals = {}
                for d in marks:
                    v1 = hs[h1](pts[d])
                    v2 = hs[h2](pts[d])
                    vals[d] = (pow(v1, e, P192) - pow(v2, e, P192)) % P192
                r = score(vals, 0)
                if r is None:
                    continue
                r.update({"family": "T1comp", "n": n, "h1": h1, "h2": h2})
                comp_rows.append(r)
    out["screen"].extend(comp_rows)
    out["composite"] = len(comp_rows)

    # ---------------- expected-extreme analysis
    M = len(out["screen"])
    def p_at_least(k, m=M):
        # P(Binomial(16, 1/2) >= k)
        from math import comb
        tot = 2**16
        return sum(comb(16, j) for j in range(k, 17)) / tot
    out["noise"] = {
        "rows": M,
        "p_row_ge_14": p_at_least(14),
        "expected_rows_ge_14": M * p_at_least(14),
        "p_some_row_16": 1 - (1 - p_at_least(16)) ** M,
        "p_some_row_15": 1 - (1 - p_at_least(15)) ** M,
    }

    # ---------------- panels for the top rows
    top = sorted(out["screen"], key=lambda r: -r["agree"])[:3]
    rng = random.Random(20261203)

    def panel_eval(row, P):
        fam = row["family"]
        if fam == "T1":
            e = pow(row["n"], -1, P192 - 1)
            h = hs[row["h"]]
            c0 = int(row["c0"]) if row["c0"].isdigit() else 0
            v = h(P)
            return (pow(v, e, P192) - c0) % P192
        if fam == "T2":
            c, = t2_cs[row["c"]]
            cp = K2.frob(c)
            e = pow(row["n"], -1, t2_order)
            hP = h2_of(P, c, cp)
            z = K2.pow(hP, e)
            return (K2.trace(z) - int(row["c0"])) % P192
        if fam == "T3":
            c = t3_cs[row["c"]]
            cp = K3.frob(c)
            e = pow(row["n"], -1, t3_order)
            x = (P[0], 0, 0)
            hP = K3.mul(K3.sub(x, c), K3.inv(K3.sub(x, cp)))
            z = K3.pow(hP, e)
            return (K3.trace(z) - int(row["c0"])) % P192
        return None

    # normalizer value at mark 2 for each top row
    for row in top:
        gv = panel_eval(row, pts[2])
        gs = chi(P192, gv)
        if gs == 0:
            continue
        agree = 0
        total = 0
        first = None
        for _ in range(512):
            d = rng.randrange(1, R192)
            P = E.mul(d, G)
            if P is None:
                continue
            v = panel_eval(row, P)
            s = chi(P192, v)
            if s == 0:
                continue
            total += 1
            if s * gs == chi(R192, d):
                agree += 1
            elif first is None:
                first = str(d)
        out["panels"].append({"row": row, "agree": agree, "total": total,
                              "first_mismatch": first})

    with open("EXTENDED_COVERAGE_RESULTS.json", "w") as f:
        json.dump(out, f, indent=1, default=str)
    # compact print
    best = sorted(out["screen"], key=lambda r: -r["agree"])[:8]
    print(json.dumps({
        "t1_valid_n": len(n_list), "rows": M,
        "noise": out["noise"],
        "best_rows": best,
        "panels": [{"row": p["row"], "agree": p["agree"], "total": p["total"]} for p in out["panels"]],
    }, indent=1, default=str)[:3000])


if __name__ == "__main__":
    main()
