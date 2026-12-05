#!/usr/bin/env sage
# The selection-function audit (CHANNELS.md C3 residual, SELECTION_AUDIT.md):
# occupancy and injectivity profiles of the natural cheap "writing maps"
# Q |-> value at the simulator lane's real-class toys, full enumeration
# over d in Z/r; plus the representation price (n-division field degree)
# at the capacity conductor.
#
# Families (full enumeration d in [0, r)):
#   x        -- the x-coordinate itself: near-full image (the control:
#               its READING is the DLP)
#   xmod_n   -- x reduced mod n (small primes and the capacity conductor
#               n*): the natural cheap "selection index"
#   kummer_l -- x^((p-1)/l) for l | p-1, l <= 7 (Lane 1's T_1 family)
#   hash2/3  -- fixed low-degree polynomial hashes mod n*
#
# Per family: image size, max preimage, collision fraction
# (1 - sum c_i(c_i-1)/(r(r-1)) over occupied slots).
#
# The birthday profile: at capacity |alphabet| ~ r, a random cheap hash
# is expected to collide on a constant fraction of pairs; injectivity
# on the challenge set is the exceptional, structured case.
#
# Writes SELECTION_AUDIT_RESULTS.json. Deterministic.

import json
from sage.all import (GF, EllipticCurve, is_prime, ZZ, Mod, gcd,
                      prime_range, next_prime, RR, isqrt)


def find_instance(pmin, pmax, rmin):
    for p in range(pmin, pmax):
        if not is_prime(ZZ(p)):
            continue
        for a in range(0, p):
            for b in range(1, p):
                if (4 * a**3 + 27 * b**2) % p == 0:
                    continue
                E0 = EllipticCurve(GF(p), [a, b])
                r = E0.order()
                if not (is_prime(ZZ(r)) and ZZ(r) >= rmin):
                    continue
                curves = [E0]
                queue = [0]
                while queue:
                    i = queue.pop(0)
                    E = curves[i]
                    for l in (2, 3, 5, 7):
                        try:
                            isos = E.isogenies_prime_degree(l)
                        except Exception:
                            isos = []
                        for phi in isos:
                            E2 = phi.codomain()
                            if not any(F.order() == E2.order()
                                       and F.is_isomorphic(E2)
                                       for F in curves):
                                curves.append(E2)
                                queue.append(len(curves) - 1)
                if len(curves) >= 3:
                    return p, E0, int(r), len(curves)
    return None


def algebra_units_order(n, t, p):
    """|A_n^x| for A_n = F_n[pi]/(pi^2 - t pi + p)."""
    Fn = GF(n)
    R = Fn["T"]
    T = R.gen()
    q = T ** 2 - Fn(t) * T + Fn(p)
    if q.is_irreducible():
        return n * n - 1
    fac = q.factor()
    if len(fac) == 2:
        return (n - 1) ** 2
    return n * (n - 1)


def stats(values):
    """(image, max preimage, collision fraction) over the enumerated d."""
    cnt = {}
    for v in values:
        cnt[v] = cnt.get(v, 0) + 1
    m = len(values)
    pairs = m * (m - 1)
    same = sum(c * (c - 1) for c in cnt.values())
    return {"image": int(len(cnt)), "max_preimage": int(max(cnt.values())),
            "collision_fraction": float(same / pairs) if pairs else 0.0}


def main():
    out = {"instances": [], "errors": []}
    bands = [(60, 110, 40), (140, 260, 90), (380, 620, 200), (900, 1300, 500)]
    tags = ["toy1_p61_class", "toy2_p149_class", "toy3_p383_class",
            "toy4_p907_class"]
    for (band, tag) in zip(bands, tags):
        (pmin, pmax, rmin) = band
        try:
            inst = find_instance(pmin, pmax, rmin)
            if inst is None:
                out["errors"].append("no instance in band %d-%d"
                                     % (pmin, pmax))
                continue
            p, E0, r, ncurves = inst
            t = ZZ(p + 1 - r)
            G = E0.gens()[0]
            rec = {"tag": tag, "p": int(p), "r": r, "trace": int(t),
                   "n_class_curves": int(ncurves)}

            # full enumeration of the challenge points
            pts = [(ZZ(d) * G) for d in range(r)]
            xs = [ZZ(Q[0]) for Q in pts]

            # capacity conductor: smallest prime n (coprime to r) with
            # |A_n^x| >= r (round 3's criterion)
            nstar = None
            for n in prime_range(3, 200):
                if gcd(ZZ(n), ZZ(r)) != 1 or ZZ(n) == ZZ(p):
                    continue
                if algebra_units_order(n, t, p) >= r:
                    nstar = int(n)
                    break
            rec["capacity_conductor"] = nstar

            fams = {}
            # control: x itself
            fams["x_control"] = stats([int(x) for x in xs])
            # small-prime modular selections
            for n in [3, 5, 11, nstar]:
                if n is None:
                    continue
                if gcd(ZZ(n), ZZ(r)) != 1:
                    continue
                fams["xmod_%d" % n] = stats([int(x) % n for x in xs])
            # Kummer powers (Lane 1 T_1)
            for l in (2, 3, 5, 7):
                if (ZZ(p) - 1) % ZZ(l) != 0:
                    continue
                e = ZZ((p - 1) // l)
                fams["kummer_%d" % l] = stats(
                    [int(pow(int(x), int(e), int(p))) for x in xs])
            # low-degree hashes mod the capacity conductor
            if nstar is not None:
                fams["hash2_mod_%d" % nstar] = stats(
                    [(int(x) ** 2 + 3 * int(x) + 7) % nstar for x in xs])
                fams["hash3_mod_%d" % nstar] = stats(
                    [(int(x) ** 3 + 5 * int(x) + 11) % nstar for x in xs])
            rec["families"] = fams

            # representation price: the n-division field degree at and
            # above the capacity conductor
            divdeg = {}
            for n in sorted(set([nstar, next_prime(nstar)]
                                if nstar is not None else [])):
                if n is None or gcd(ZZ(n), ZZ(r)) != 1:
                    continue
                try:
                    divdeg[int(n)] = int(E0.division_field(n).degree())
                except Exception as exc:
                    divdeg[int(n)] = "error: %r" % (exc,)
            rec["division_field_degrees"] = divdeg

            out["instances"].append(rec)
        except Exception as exc:
            out["errors"].append("band %d-%d: %r" % (pmin, pmax, exc))

    out["notes"] = [
        "full enumeration over d in Z/r at each toy; per family: image "
        "size, max preimage, and the fraction of d-pairs that collide "
        "(indistinguishable through that map alone)",
        "x_control has near-half image (x is 2-to-1) and NO cheap "
        "reading -- its reading is the DLP itself; it is the control, "
        "not a candidate",
        "modular/Kummer/hash families are cheap and their outputs are "
        "small selections; at the capacity conductor the alphabet "
        "hosts r values but random low-degree hashes collide on a "
        "constant fraction of pairs (the birthday profile): "
        "injectivity on the challenge set is the exceptional, "
        "structured case",
        "division_field_degrees: the representation price of "
        "conductor-n level data at/above the capacity conductor -- "
        "the field the Q-dependent level arithmetic lives in",
    ]

    with open("SELECTION_AUDIT_RESULTS.json", "w") as f:
        json.dump(out, f, indent=1, sort_keys=True)
    for rec in out["instances"]:
        print(rec["tag"], "p=%d r=%d n*=%s" % (
            rec["p"], rec["r"], rec["capacity_conductor"]))
        for name, st in sorted(rec["families"].items()):
            print("  %-16s image=%4d maxpre=%4d coll=%.3f" % (
                name, st["image"], st["max_preimage"],
                st["collision_fraction"]))
        print("  division degrees:", rec["division_field_degrees"])
    print("errors:", out["errors"])


main()
