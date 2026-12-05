#!/usr/bin/env sage
# The lambda-density law: how quickly do loop scalars cover F_r^x as the
# closed-walk length grows, on real isogeny classes; and the no-gain sweep
# of the birthday search across move probabilities.
#
# Sampling random closed walks needs only graph combinatorics and the
# per-edge scalars mu_e (lambda = prod mu along the walk): no point
# operations.  The point-level model is used only for the no-gain sweep.
#
# Writes LAMBDA_DENSITY_RESULTS.json.  Deterministic (fixed seeds).

import json
import random as pyrandom
from sage.all import GF, EllipticCurve, is_prime, ZZ, RR


def build_class(E0, degrees=(2, 3, 5, 7)):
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
                curves, edges = build_class(E0)
                if len(curves) >= 3 and len(edges) >= 4:
                    return p, E0, int(r), curves, edges
        # deterministic but bounded scan
    return None


def instance_data(p, E0, r, curves, edges):
    G0 = E0.gens()[0]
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
    dtab = []
    for k in range(len(curves)):
        tab = {}
        cur = None
        for m in range(1, r):
            cur = Gcur[k] if cur is None else cur + Gcur[k]
            tab[cur] = m
        dtab.append(tab)
    mus = []
    for (i, j, _l, fn) in edges:
        Q = fn(Gcur[i])
        mus.append(dtab[j][Q] % r)
    return G0, Gcur, mus


def main():
    out = {"instances": [], "no_gain_sweep": {}, "errors": []}

    bands = [(60, 110, 40), (140, 260, 90), (380, 620, 200), (900, 1300, 500)]
    instances = []
    for (pmin, pmax, rmin) in bands:
        try:
            inst = find_instance(pmin, pmax, rmin)
            if inst is None:
                out["errors"].append("no instance in band %d-%d" % (pmin, pmax))
                continue
            instances.append(inst)
        except Exception as exc:
            out["errors"].append("band %d-%d: %r" % (pmin, pmax, exc))

    rng = pyrandom.Random(int(20261204))
    for (p, E0, r, curves, edges) in instances:
        try:
            G0, Gcur, mus = instance_data(p, E0, r, curves, edges)
            adj = {}
            for e, (i, j, _l, _fn) in enumerate(edges):
                adj.setdefault(i, []).append((j, mus[e]))
            Fqx = Integer(r - 1)  # order of F_r^x
            rec = {"p": int(p), "r": r, "n_curves": len(curves),
                   "n_edges": len(edges),
                   "edge_degrees": sorted(set(int(e[2]) for e in edges)),
                   "coverage": []}
            all_lams = set([1])
            for L in range(2, 11):
                accepted = 0
                attempts = 0
                lams = set()
                max_attempts = 120000
                target = 4000
                while accepted < target and attempts < max_attempts:
                    attempts += 1
                    ci = 0
                    lam = 1
                    ok = True
                    for _step in range(L):
                        cand = adj.get(ci)
                        if not cand:
                            ok = False
                            break
                        j, mu = cand[rng.randrange(len(cand))]
                        ci = j
                        lam = lam * mu % r
                    if ok and ci == 0 and lam != 0:
                        accepted += 1
                        lams.add(lam)
                all_lams.update(lams)
                rec["coverage"].append({
                    "L": L, "accepted": accepted, "attempts": attempts,
                    "distinct": len(lams),
                    "fraction": len(lams) / float(r - 1),
                })
            # the subgroup generated by all observed loop scalars
            H = set([1])
            frontier = set([1])
            while frontier:
                newf = set()
                for x in frontier:
                    for y in all_lams:
                        z = x * y % r
                        if z not in H:
                            H.add(z)
                            newf.add(z)
                frontier = newf
                if len(H) > 200000:
                    break
            rec["H_size"] = len(H)
            rec["H_index_in_Frx"] = (r - 1) // len(H) if (r - 1) % len(H) == 0 else None
            rec["H_fraction"] = len(H) / float(r - 1)
            out["instances"].append(rec)
        except Exception as exc:
            out["errors"].append("instance p=%d: %r" % (p, exc))

    # ---------------- no-gain sweep on the smallest instance
    try:
        p, E0, r, curves, edges = instances[0]
        G0, Gcur, mus = instance_data(p, E0, r, curves, edges)

        def search(seed, move_prob):
            m_rng = pyrandom.Random(int(seed))
            d = pyrandom.Random(int(seed) + int(50000)).randrange(1, r)
            group_ops = 0
            moves = 0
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
            for step in range(4 * r):
                for which in (0, 1):
                    h = w1 if which == 0 else w2
                    cand = [e for e, ed in enumerate(edges) if ed[0] == h["ci"]]
                    if m_rng.random() < move_prob and cand:
                        e = cand[m_rng.randrange(len(cand))]
                        i, j, _l, fn = edges[e]
                        mu = mus[e]
                        moves += 1
                        h2 = {"ci": j, "P": fn(h["P"]),
                              "a": mu * h["a"] % r, "b": mu * h["b"] % r,
                              "tok": tok(j, fn(h["P"]))}
                    else:
                        group_ops += 1
                        h2 = {"ci": h["ci"], "P": h["P"] + h["P"],
                              "a": 2 * h["a"] % r, "b": 2 * h["b"] % r,
                              "tok": tok(h["ci"], h["P"] + h["P"])}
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
                                return group_ops, moves, step + 1
                    else:
                        seen[h2["tok"]] = h2
            return None, None, None

        for q in (0.0, 0.25, 0.5, 0.75, 1.0):
            tots = []
            gops = []
            movs = []
            for t in range(30):
                g, mv, st = search(int(90000 + t), q)
                if g is None:
                    continue
                tots.append(g + mv)
                gops.append(g)
                movs.append(mv)
            if tots:
                tots.sort()
                out["no_gain_sweep"]["q=%.2f" % q] = {
                    "trials": len(tots), "median_total": tots[len(tots) // 2],
                    "median_group_ops": sorted(gops)[len(gops) // 2],
                    "median_moves": sorted(movs)[len(movs) // 2],
                }
        out["no_gain_sweep"]["r"] = r
        out["no_gain_sweep"]["sqrt_r"] = float(RR(sqrt(RR(r))))
    except Exception as exc:
        out["errors"].append("no_gain_sweep: %r" % exc)

    with open("LAMBDA_DENSITY_RESULTS.json", "w") as f:
        json.dump(out, f, indent=1, default=str)
    print(json.dumps(out, indent=1, default=str)[:3500])


main()
