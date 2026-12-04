#!/usr/bin/env sage
# Empirical validation of the corrected lemma's B^2/N law: success rate
# of a budget-capped mixed-walk search as a function of the total budget
# B, on a prime-order instance with N ~ 10^4.
#
# Predicted: P_succ(B) ~ c B^2 / N in the small-B regime, crossing to
# near-certainty around B ~ sqrt(N); ratio signature P(2B)/P(B) ~ 4.
#
# Writes BIRTHDAY_SCALING_RESULTS.json.  Deterministic (fixed seeds).

import json
import random as pyrandom
from sage.all import GF, EllipticCurve, is_prime, ZZ, RR


def build_class(E0, degrees=(2, 3, 5)):
    curves = [E0]
    edges = []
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
                if tuple(int(v) for v in E2.ainvs()) == tuple(int(v) for v in curves[k].ainvs()):
                    fn = phi
                else:
                    iso = E2.isomorphisms(curves[k])[0]
                    fn = lambda P, phi=phi, iso=iso: iso(phi(P))
                edges.append((i, k, l, fn))
    return curves, edges


def find_instance(pmin, pmax, rmin, rmax):
    for p in range(pmin, pmax):
        if not is_prime(ZZ(p)):
            continue
        for a in range(0, min(p, 60)):
            for b in range(1, min(p, 60)):
                if (4 * a**3 + 27 * b**2) % p == 0:
                    continue
                E0 = EllipticCurve(GF(p), [a, b])
                r = E0.order()
                if not (is_prime(ZZ(r)) and rmin <= ZZ(r) <= rmax):
                    continue
                curves, edges = build_class(E0)
                if len(curves) >= 2 and len(edges) >= 2:
                    return p, E0, int(r), curves, edges
    return None


def main():
    out = {"instance": {}, "rates": [], "errors": []}
    inst = find_instance(4000, 15000, 9000, 12000)
    if inst is None:
        out["errors"].append("no instance found in band")
        with open("BIRTHDAY_SCALING_RESULTS.json", "w") as f:
            json.dump(out, f, indent=1, default=str)
        return
    p, E0, r, curves, edges = inst
    G0 = E0.gens()[0]
    # canonical generators and per-edge scalars mu
    Gcur = [None] * len(curves)
    Gcur[0] = G0
    bfs = [0]
    while bfs:
        i = bfs.pop(0)
        for (a, b, _l, fn) in edges:
            if a == i and Gcur[b] is None:
                Gcur[b] = fn(Gcur[i])
                bfs.append(b)
    for Gk in Gcur:
        assert Gk is not None and Gk.order() == r
    # discrete logs via baby-step giant-step (r ~ 10^4: brute table is fine)
    tab = {}
    cur = None
    for m in range(1, r):
        cur = G0 if cur is None else cur + G0
        tab[cur] = m
    dtab = [tab]
    for k in range(1, len(curves)):
        t = {}
        cur = None
        for m in range(1, r):
            cur = Gcur[k] if cur is None else cur + Gcur[k]
            t[cur] = m
        dtab.append(t)
    mus = []
    for (i, j, _l, fn) in edges:
        Q = fn(Gcur[i])
        mus.append(dtab[j][Q] % r)

    out["instance"] = {"p": int(p), "r": r, "n_curves": len(curves),
                       "n_edges": len(edges),
                       "edge_degrees": sorted(set(int(e[2]) for e in edges)),
                       "sqrt_r": float(RR(sqrt(RR(r))))}

    def search(seed, budget, move_prob=0.5):
        m_rng = pyrandom.Random(int(seed))
        d = pyrandom.Random(int(seed) + int(50000)).randrange(1, r)
        tokens = {}

        def tok(ci, P):
            key = (ci, "O") if P.is_zero() else (ci, int(P[0]), int(P[1]))
            if key not in tokens:
                tokens[key] = m_rng.getrandbits(64)
            return tokens[key]

        hG = {"ci": 0, "P": G0, "a": 1, "b": 0, "tok": tok(0, G0)}
        hQ = {"ci": 0, "P": d * G0, "a": 0, "b": 1, "tok": tok(0, d * G0)}
        seen = {hG["tok"]: hG, hQ["tok"]: hQ}
        w1, w2 = hG, hQ
        spent = 0
        while spent < budget:
            for which in (0, 1):
                if spent >= budget:
                    break
                h = w1 if which == 0 else w2
                cand = [e for e, ed in enumerate(edges) if ed[0] == h["ci"]]
                if m_rng.random() < move_prob and cand:
                    e = cand[m_rng.randrange(len(cand))]
                    i, j, _l, fn = edges[e]
                    mu = mus[e]
                    P2 = fn(h["P"])
                    h2 = {"ci": j, "P": P2, "a": mu * h["a"] % r,
                          "b": mu * h["b"] % r, "tok": tok(j, P2)}
                else:
                    P2 = h["P"] + h["P"]
                    h2 = {"ci": h["ci"], "P": P2, "a": 2 * h["a"] % r,
                          "b": 2 * h["b"] % r, "tok": tok(h["ci"], P2)}
                spent += 1
                if which == 0:
                    w1 = h2
                else:
                    w2 = h2
                if h2["tok"] in seen:
                    other = seen[h2["tok"]]
                    bcoef = (other["b"] - h2["b"]) % r
                    acoef = (other["a"] - h2["a"]) % r
                    if bcoef != 0:
                        d_guess = (-acoef) % r * inverse_mod(bcoef, r) % r
                        if d_guess * G0 == d * G0:
                            return True, spent
                else:
                    seen[h2["tok"]] = h2
        return False, spent

    for B in (25, 50, 100, 200, 400, 800):
        succ = 0
        trials = 40
        med_steps = []
        for t in range(trials):
            ok, spent = search(int(300000 + t), B)
            if ok:
                succ += 1
                med_steps.append(spent)
        med_steps.sort()
        out["rates"].append({
            "B": B, "trials": trials, "successes": succ,
            "rate": succ / float(trials),
            "median_steps_on_success": med_steps[len(med_steps) // 2] if med_steps else None,
            "bound_B2_over_2r": float(B * B / (2.0 * r)),
        })

    with open("BIRTHDAY_SCALING_RESULTS.json", "w") as f:
        json.dump(out, f, indent=1, default=str)
    print(json.dumps(out, indent=1, default=str)[:3000])


main()
