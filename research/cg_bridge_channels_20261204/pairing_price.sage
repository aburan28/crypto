#!/usr/bin/env sage
# The pairing-channel price (CHANNELS.md C2) at the simulator lane's
# four real-class toys (recovered by the same deterministic scan as
# lambda_density.sage) plus one pinned generic 61-bit prime-order
# instance (a P-192-like instance in miniature: non-special trace,
# non-anomalous).
#
# For each instance (p, r):
#  - trace flags: anomalous (t = 1, Smart-trivial DLP, pairing
#    degenerate), special-trace disclosure (|t| <= 2);
#  - embedding degree k = ord_r(p) when computable (r - 1 smooth
#    enough to factor), else the KMAX lower bound;
#  - the MOV transfer price: bits(p^k) against bits(r) -- the
#    pairing channel helps only if the F_{p^k} DLP is cheaper than
#    generic rho on r, which needs bits(p^k) to be small relative to
#    bits(r); we report the overhead ratio.
#
# Writes PAIRING_PRICE_RESULTS.json. Deterministic (fixed seeds).

import json
import random as pyrandom
from sage.all import GF, EllipticCurve, is_prime, ZZ, RR, Mod, factor


def build_class(E0, degrees=(2, 3, 5, 7)):
    curves = [E0]
    queue = [0]
    while queue:
        i = queue.pop(0)
        E = curves[i]
        for l in degrees:
            try:
                isos = E.isogenies_prime_degree(l)
            except Exception:
                isos = []
            for phi in isos:
                E2 = phi.codomain()
                k = None
                for idx, F in enumerate(curves):
                    if F.order() == E2.order() and F.is_isomorphic(E2):
                        k = idx
                        break
                if k is None:
                    curves.append(E2)
                    k = len(curves) - 1
                    queue.append(k)
    return curves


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
                curves = build_class(E0)
                if len(curves) >= 3:
                    return p, E0, int(r), len(curves)
    return None


def find_generic_instance(nbits=61, seed=20261204):
    rng = pyrandom.Random(int(seed))
    p = ZZ(2)**nbits
    while true:
        p = p.next_prime()
        for _ in range(200):
            a = ZZ(rng.randrange(1, int(p)))
            b = ZZ(rng.randrange(1, int(p)))
            if (4 * a**3 + 27 * b**2) % p == 0:
                continue
            E = EllipticCurve(GF(p), [a, b])
            r = E.order()
            if is_prime(ZZ(r)):
                t = ZZ(p + 1 - r)
                if abs(t) > 10:  # generic trace: no special-trace flag
                    return int(p), E, int(r), t
    return None


KMAX = 200000


def emb_degree(p, r):
    """ord_r(p): exact when factorable, else a KMAX lower bound.

    Returns (kind, value): ('exact', k) | ('lower_bound', KMAX) |
    ('degenerate_anomalous', None) when r | p."""
    if ZZ(r).divides(ZZ(p)):
        return ("degenerate_anomalous", None)
    if ZZ(p - 1) % ZZ(r) == 0:
        return ("exact", 1)
    x = ZZ(p) % ZZ(r)
    try:
        k = Mod(x, ZZ(r)).multiplicative_order()
        return ("exact", int(k))
    except Exception:
        pass
    cur = ZZ(1)
    for kk in range(1, KMAX + 1):
        cur = (cur * x) % ZZ(r)
        if cur == 1:
            return ("exact", kk)
    return ("lower_bound", KMAX)


def price_record(p, r, t, tag):
    kind, k = emb_degree(p, r)
    rec = {"tag": tag, "p": int(p), "r": int(r), "trace": int(t),
           "anomalous": bool(int(t) == 1),
           "special_trace": bool(abs(int(t)) <= 2 and int(t) != 1),
           "embedding_degree_kind": kind}
    bits_r = int(ZZ(r).nbits())
    rec["bits_r"] = bits_r
    if kind == "exact" and k is not None:
        bits_field = float(RR(k) * RR(ZZ(p)).log(2))
        rec["k"] = int(k)
        rec["bits_p_pow_k"] = bits_field
        rec["mov_overhead_bits"] = float(bits_field - bits_r / 2.0)
    elif kind == "lower_bound":
        bits_field = float(RR(k) * RR(ZZ(p)).log(2))
        rec["k_lower_bound"] = int(k)
        rec["bits_p_pow_k_lower_bound"] = bits_field
        rec["mov_overhead_bits_lower_bound"] = float(bits_field - bits_r / 2.0)
    return rec


def main():
    out = {"instances": [], "notes": [], "errors": []}

    bands = [(60, 110, 40), (140, 260, 90), (380, 620, 200), (900, 1300, 500)]
    tags = ["toy1_p61_class", "toy2_p149_class", "toy3_p383_class",
            "toy4_p907_class"]
    for (band, tag) in zip(bands, tags):
        (pmin, pmax, rmin) = band
        try:
            inst = find_instance(pmin, pmax, rmin)
            if inst is None:
                out["errors"].append("no instance in band %d-%d" % (pmin, pmax))
                continue
            p, E0, r, ncurves = inst
            t = ZZ(p + 1 - r)
            rec = price_record(p, r, t, tag)
            rec["n_class_curves"] = int(ncurves)
            out["instances"].append(rec)
        except Exception as exc:
            out["errors"].append("band %d-%d: %r" % (pmin, pmax, exc))

    try:
        p, E, r, t = find_generic_instance(61, 20261204)
        rec = price_record(p, r, t, "generic61")
        rec["curve"] = [int(v) for v in E.ainvs()]
        out["instances"].append(rec)
    except Exception as exc:
        out["errors"].append("generic61: %r" % (exc,))

    out["notes"] = [
        "anomalous toys (trace 1) have trivial DLP by Smart's attack and "
        "degenerate pairings (r | p): they measure the label algebra of the "
        "model, NOT instance security; flagged here as a disclosure",
        "the pairing channel helps only when the F_{p^k} DLP is cheaper "
        "than generic rho on r; positive mov_overhead_bits means the "
        "transfer field is strictly larger than the rho price",
        "embedding degrees use multiplicative_order (r-1 factored); the "
        "generic61 instance reports a lower bound when the order exceeds "
        "KMAX without a small factor certificate",
    ]

    with open("PAIRING_PRICE_RESULTS.json", "w") as f:
        json.dump(out, f, indent=1, sort_keys=True)
    for rec in out["instances"]:
        print(rec.get("tag"), "p=%d r=%d t=%d" % (rec["p"], rec["r"], rec["trace"]),
              rec.get("embedding_degree_kind"), rec.get("k", rec.get("k_lower_bound")))
    print("errors:", out["errors"])


main()
