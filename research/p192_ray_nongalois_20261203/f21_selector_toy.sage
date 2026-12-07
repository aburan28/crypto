#!/usr/bin/env sage
# (F_42, F_21) total-selector construction: toy verification.
#
# Construction (this round): over F_p with 3 | p-1 (mu_3 in F_p), let
#   M = F_p(E)(s), s^3 = g  (g = x^2+1, never 0 on F_p-points for p=3 mod 4),
#   tau in Gal(M/E): s |-> omega s  (omega in mu_3),
#   any u in M^x;  h := 1/(tau^2(u) * tau(u)^2 * u^4)   -- then the lift
#   tau(z) = u z^2 of tau to Y = M(z), z^7 = h, satisfies tau^3 = id and
#   tau(z)^7 = tau(h) IDENTICALLY (coboundary identity, checked in code).
# The group <T_j : z |-> zeta^j z, tau> is C_7 x|_2 C_3 = F_21, and the
# degree-7 cover X = E(w), w = z + tau z + tau^2 z, has letters
#   w_k = zeta^k z + u zeta^{2k} z^2 + tau(u) u^2 zeta^{4k} z^4,
# whose elementary symmetric functions are tau- and T-invariant, hence the
# septic F_P(W) = prod (W - w_k) lies in F_p[W] (checked at every point).
#
# Predictions verified:
#  P1  for ord_7(p) = 6 (p = 19): the arithmetic group is F_42, the
#      Frobenius coset is the total coset (a in {3,5,6}); every rational
#      point has EXACTLY ONE F_p-letter, with Frobenius cycle type [1,6];
#  P2  for ord_7(p) = 3 (p = 37): the arithmetic group collapses to F_21,
#      Chebotarev runs over the whole group, and the fiber root count
#      varies (0/1/7) -- not total;
#  S   the selector w*(P) (the unique rational letter) screened against
#      the scalar sign chi_r(d) on full prime-order toy panels.
#
# Deterministic; outputs F21_TORUS_TOY_RESULTS.json.

import json


def f21_toy(p, u_choice="x-s", max_curves=2):
    Fp = GF(p)
    K = GF(p**6, name="a")
    sgn = -1 if u_choice == "x-s" else 1
    omega = Fp.multiplicative_generator() ** ((p - 1) // 3)
    assert omega**3 == 1 and omega != 1
    zeta = K.multiplicative_generator() ** ((K.order() - 1) // 7)
    zz = zeta
    order = 1
    while zz != 1:
        zz *= zeta
        order += 1
    assert order == 7

    out = {"p": p, "u_choice": u_choice, "ord7_p": Mod(p, 7).multiplicative_order(), "curves": []}

    # prime-order curves
    curves = []
    for a in range(0, p):
        for b in range(1, p):
            if (4 * a**3 + 27 * b**2) % p == 0:
                continue
            E = EllipticCurve(GF(p), [a, b])
            N = E.order()
            if N in (13, 17, 19, 23, 29, 31, 37, 41, 43, 47) and is_prime(N):
                curves.append(E)
        if len(curves) >= max_curves:
            break

    for E in curves[:max_curves]:
        r = E.order()
        G = E.gens()[0]
        dlog = {}
        cur = None
        for d in range(1, r):
            cur = G if cur is None else cur + G
            dlog[cur] = d

        res = {"curve": [int(c) for c in E.ainvs()[2:]], "r": int(r),
               "points": 0, "exactly_one": 0, "cycle_types": {},
               "degenerate": 0, "infeasible": 0, "coeffs_in_Fp": 0,
               "selector_screen": [], "checks": {"tau_lift": 0, "z7_h": 0}}

        wstar = {}
        for P in E.points():
            if P.is_zero():
                continue
            res["points"] += 1
            xP = Fp(P[0])
            gP = xP**2 + 1
            if gP == 0:
                res["degenerate"] += 1
                continue
            # cube roots of gP: over F_p if gP is a cube, else in F_{p^3} < K
            Rx = PolynomialRing(Fp, "S")
            Sx = Rx.gen()
            rts = (Sx**3 - gP).roots()
            if rts:
                s0 = K(rts[0][0])
            else:
                RK = PolynomialRing(K, "S")
                Sk = RK.gen()
                rts = (Sk**3 - K(gP)).roots()
                if not rts:
                    res["degenerate"] += 1
                    continue
                s0 = rts[0][0]
            # u = x - s and its tau-conjugates evaluated at Q0 = (P, s0)
            u0 = K(xP) + K(sgn) * s0
            u1 = K(xP) + K(sgn) * K(omega) * s0
            u2 = K(xP) + K(sgn) * K(omega**2) * s0
            if u0 == 0 or u1 == 0 or u2 == 0:
                res["degenerate"] += 1
                continue
            h0 = 1 / (u2 * u1**2 * u0**4)
            # h at the image point Q1 (s0 -> omega*s0 in the h-formula):
            u0q1 = K(xP) + K(sgn) * K(omega) * s0
            u1q1 = K(xP) + K(sgn) * K(omega**2) * s0
            u2q1 = K(xP) + K(sgn) * s0
            hQ1 = 1 / (u2q1 * u1q1**2 * u0q1**4)
            # 7th root of h0
            q3 = p**3
            if gcd(7, q3 - 1) == 1:
                e7 = inverse_mod(7, q3 - 1)
                z0 = h0**e7
                feasible = True
            else:
                if h0 ** ((q3 - 1) // 7) != 1:
                    res["infeasible"] += 1
                    continue
                e7 = inverse_mod(7, (q3 - 1) // 7)
                z0 = h0**e7
                feasible = True
            assert z0**7 == h0
            res["checks"]["z7_h"] += 1
            # tau-lift check: (u0 * z0^2)^7 == h(Q1)
            if (u0 * z0**2) ** 7 == hQ1:
                res["checks"]["tau_lift"] += 1
            # letters
            v0 = u1 * u0**2  # tau(u) * u^2 at Q0
            letters = []
            for k in range(7):
                zk = zeta**k * z0
                w = zk + u0 * zk**2 + v0 * zk**4
                letters.append(w)
            if len(set(letters)) != 7:
                res["degenerate"] += 1
                continue
            # Frobenius permutation on the letters
            perm = []
            okp = True
            for k in range(7):
                tgt = letters[k] ** p
                try:
                    j = letters.index(tgt)
                except ValueError:
                    okp = False
                    break
                perm.append(j)
            if not okp:
                res["degenerate"] += 1
                continue
            # cycle type
            seen = [False] * 7
            cyc = []
            for i in range(7):
                if not seen[i]:
                    j = i
                    L = 0
                    while not seen[j]:
                        seen[j] = True
                        j = perm[j]
                        L += 1
                    cyc.append(L)
            cyc = sorted(cyc)
            res["cycle_types"][str(cyc)] = res["cycle_types"].get(str(cyc), 0) + 1
            # F_p-rational letters (fixed points)
            nfix = sum(1 for k in range(7) if perm[k] == k)
            if nfix == 1:
                res["exactly_one"] += 1
                wstar[P] = [letters[k] for k in range(7) if perm[k] == k][0]
            # septic coefficients in F_p?
            Wt = PolynomialRing(K, "W")
            Wp = Wt.gen()
            FP = prod(Wp - letters[k] for k in range(7))
            if all(c**p == c for c in FP.coefficients()):
                res["coeffs_in_Fp"] += 1

        # screen: chi_p(w*(P) - c) vs chi_r(d)
        if wstar:
            Gw = wstar.get(G)
            for c0 in (0, 1):
                if Gw is None:
                    continue
                gs = kronecker(Fp(Gw) - c0, p) if (Fp(Gw) - c0) % p != 0 else 0
                if gs == 0:
                    continue
                agree = 0
                tot = 0
                first = None
                for P, w in wstar.items():
                    d = dlog[P]
                    v = (Fp(w) - c0) % p
                    if v == 0:
                        continue
                    s = kronecker(v, p) * gs
                    tot += 1
                    if s == kronecker(d, r):
                        agree += 1
                    elif first is None:
                        first = d
                res["selector_screen"].append(
                    {"c0": int(c0), "agree": agree, "total": tot,
                     "first_mismatch": first}
                )
        out["curves"].append(res)
    return out


with open("F21_TORUS_TOY_RESULTS.json", "w") as f:
    data = {"p19_positive": None, "p19_uprobe": None, "p37_negative": None, "errors": []}
    try:
        data["p19_positive"] = f21_toy(19)
    except Exception as exc:
        import traceback

        data["errors"].append("p19: " + repr(exc) + "\n" + traceback.format_exc()[-1500:])
    try:
        data["p19_uprobe"] = f21_toy(19, u_choice="x+s", max_curves=1)
    except Exception as exc:
        import traceback

        data["errors"].append("p19 uprobe: " + repr(exc) + "\n" + traceback.format_exc()[-1500:])
    try:
        data["p37_negative"] = f21_toy(37)
    except Exception as exc:
        import traceback

        data["errors"].append("p37: " + repr(exc) + "\n" + traceback.format_exc()[-1500:])
    json.dump(data, f, indent=1, default=str)

print(json.dumps(data, indent=1, default=str)[:4000])
