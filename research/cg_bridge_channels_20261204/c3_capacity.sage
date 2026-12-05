#!/usr/bin/env sage
# C3's capacity audit (CHANNELS.md C3, C3_DICHOTOMY.md): what a
# point-to-class encoding needs, measured at the simulator lane's
# real-class toys (recovered by the same deterministic scan).
#
# M1 -- subgroup-level constructions are D-free: <[d]G> = <G> for
#       gcd(d, r) = 1, so quotient curves E/<[d]G> are all equal (the
#       same curve, off-crater: the order changes). Verified for a
#       sample of d at each toy.
#
# M2 -- the alphabet-capacity ladder: for conductors n coprime to r,
#       the level-structure alphabet is governed by the unit group of
#       the Frobenius algebra A_n = F_n[pi]/(pi^2 - t*pi + p):
#         inert (q irreducible):     cyclic of order n^2 - 1
#         split (two roots):         (F_n^x)^2, order (n-1)^2
#         ramified (double root):    order n(n-1)
#       The conductor needed to host r values is ~ sqrt(r) (inert);
#       the internal DLP cost proxy is the largest prime factor of the
#       largest cyclic component.
#
# M3 -- the n | r branch price: the embedding degree k = ord_r(p)
#       (round 1's measurement, recomputed for this freeze) -- the
#       r-division field where r-level arithmetic lives.
#
# Writes C3_CAPACITY_RESULTS.json. Deterministic.

import json
from sage.all import (GF, EllipticCurve, is_prime, ZZ, Mod, gcd, factor,
                      prime_range)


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


def algebra_row(n, t, p):
    """(type, unit order, largest cyclic component) of
    (F_n[pi]/(pi^2 - t pi + p))^x."""
    Fn = GF(n)
    R = Fn["T"]
    T = R.gen()
    q = T ** 2 - Fn(t) * T + Fn(p)
    if q.is_irreducible():
        typ = "inert"
        order = n * n - 1
        cyc = n * n - 1
    else:
        fac = q.factor()
        degs = [(f.degree(), e) for (f, e) in fac]
        if sum(d * e for (d, e) in degs) == 2 and len(fac) == 2:
            typ = "split"
            order = (n - 1) ** 2
            cyc = n - 1
        else:
            typ = "ramified"
            order = n * (n - 1)
            cyc = max(n, n - 1)
    lpf = max([ZZ(1)] + [ZZ(f) for (f, _e) in factor(ZZ(cyc))])
    return {"n": int(n), "type": typ, "units_order": int(order),
            "largest_cyclic": int(cyc), "largest_prime_factor": int(lpf),
            "dlog_cost_bits": float(ZZ(lpf).nbits() / 2.0)}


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
            rec = {"tag": tag, "p": int(p), "r": r, "trace": int(t),
                   "frobenius_disc": int(t ** 2 - 4 * ZZ(p)),
                   "n_class_curves": int(ncurves)}

            # M1: subgroup-level D-freeness. With #E = r prime, G
            # generates E(F_p), and pi - [1] is an endomorphism of
            # degree r with kernel exactly E(F_p): so E/<G> = E/ker(pi-1)
            # = E0 itself, and <[d]G> = <G> makes every d-quotient
            # identical. Recorded as j-equality against j(E0).
            G = E0.gens()[0]
            j0 = int(E0.j_invariant())
            jG = int(E0.isogeny(G).codomain().j_invariant())
            quot = {"j_of_E0": j0, "j_of_E_over_G": jG,
                    "quotient_is_E0": bool(jG == j0),
                    "js_all_equal": True, "rows": []}
            for d in (2, 3, 5, 7, 11, 13):
                if gcd(ZZ(d), ZZ(r)) != 1:
                    continue
                Q = ZZ(d) * G
                Eq = E0.isogeny(Q).codomain()
                jq = int(Eq.j_invariant())
                quot["rows"].append({"d": int(d), "j": jq,
                                     "order": int(Eq.order())})
                if jq != jG:
                    quot["js_all_equal"] = False
            quot["all_rows_are_E0"] = bool(
                all(row["j"] == j0 for row in quot["rows"]))
            rec["m1_subgroup_quotients"] = quot

            # M2: capacity ladder (primes n <= 61 coprime to r, n != p)
            ladder = []
            capacity_n = None
            for n in prime_range(3, 62):
                if gcd(ZZ(n), ZZ(r)) != 1 or ZZ(n) == ZZ(p):
                    continue
                row = algebra_row(n, t, p)
                ladder.append(row)
                if capacity_n is None and row["units_order"] >= r:
                    capacity_n = int(n)
            rec["m2_ladder"] = ladder
            rec["m2_capacity_conductor"] = capacity_n
            rec["m2_capacity_note"] = (
                "smallest prime conductor in the ladder whose alphabet "
                "hosts r values; inert growth n^2-1 puts it near "
                "sqrt(r) = %s" % RR(ZZ(r)).sqrt().round())

            # M3: the n | r branch price (embedding degree)
            if ZZ(r) == ZZ(p):
                rec["m3_embedding_degree"] = "degenerate (r = p, anomalous)"
            else:
                rec["m3_embedding_degree"] = int(
                    Mod(ZZ(p), ZZ(r)).multiplicative_order())
            out["instances"].append(rec)
        except Exception as exc:
            out["errors"].append("band %d-%d: %r" % (pmin, pmax, exc))

    out["notes"] = [
        "M1: <[d]G> = <G> for gcd(d, r) = 1, so E/<[d]G> = E/<G> for "
        "every d -- subgroup-level constructions are D-free; at prime "
        "order G generates E(F_p) and the quotient is the endomorphism "
        "pi - [1] (degree r, kernel E(F_p)), so E/<G> = E0 itself",
        "M2: the level alphabet for conductor n coprime to r is "
        "governed by the Frobenius algebra units; hosting r values "
        "needs conductor ~ sqrt(r); the writing map into this D-free "
        "alphabet is the Lane-1 selector world (the obstruction side)",
        "M3: conductor r (the only divisor of r, prime) puts the level "
        "arithmetic in the r-division field, priced by the embedding "
        "degree -- the C2 channel; with the vectorization oracle "
        "charged per call, the fiber's internal DLP hardness is "
        "irrelevant and the binding constraint is the encoding cost",
    ]

    with open("C3_CAPACITY_RESULTS.json", "w") as f:
        json.dump(out, f, indent=1, sort_keys=True)
    for rec in out["instances"]:
        print(rec["tag"], "p=%d r=%d t=%d D=%d" % (
            rec["p"], rec["r"], rec["trace"], rec["frobenius_disc"]))
        print("  M1 equal-j=%s is-E0=%s | M2 capacity n=%s "
              "(sqrt(r)~%s) | M3 k=%s" % (
                  rec["m1_subgroup_quotients"]["js_all_equal"],
                  rec["m1_subgroup_quotients"]["quotient_is_E0"],
                  rec["m2_capacity_conductor"],
                  RR(ZZ(rec["r"])).sqrt().round(),
                  rec["m3_embedding_degree"]))
        types = {}
        for row in rec["m2_ladder"]:
            types[row["type"]] = types.get(row["type"], 0) + 1
        print("  ladder types:", types)
    print("errors:", out["errors"])


main()
