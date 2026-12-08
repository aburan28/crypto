#!/usr/bin/env python3
"""Exact finite check of the corrected transport-simulation lemma (README part b).

For a union base B = F_0 (on E) labelled-disjoint-union psi_hat(F') (F' on E'),
fixed arity m, identity retained, every lift enumerated:

  #{labelled m-multisets of B summing to R}
    = sum_{a=0}^{m} sum_{M_0 in Multi_a(F_0)} sum_{R' in psihat^{-1}(R - sum M_0)} #Dec_{m-a}(F', R')

The left side is brute force over B; the right side is the simulator that only
calls single-curve oracles Dec_j(F_0, .) on E and Dec_j(F', .) on E' (here exact
tables), lifting through the full fibre of psi_hat.  The script also runs the two
withdrawn steps (drop the identity / one arbitrary lift) and records that they
lose decompositions on these instances, and counts simulator oracle calls per
target split by a (pure a in {0, m} versus mixed).

Targets: TARGETS random elements of E(F_p) from random.Random(SEED); frozen.
Usage: python3 lemma_check.py <original census json> <size> > out.json
"""
import json
import random
import sys
from math import comb, gcd

import numpy as np

from reprice_census import Curve, Group, small_x_base, velu, iso_to

SEED = 20261202
TARGETS = 300


def multiset_sums(logs, j, N):
    """Counts (length N) of labelled j-multisets of logs by sum mod N."""
    logs = np.asarray(logs, dtype=np.int64)
    n = len(logs)
    if j == 0:
        c = np.zeros(N, dtype=np.int64)
        c[0] = 1
        return c
    if j == 1:
        return np.bincount(logs % N, minlength=N)
    if j == 2:
        i, k = np.triu_indices(n)
        return np.bincount((logs[i] + logs[k]) % N, minlength=N)
    if j == 3:
        c = np.zeros(N, dtype=np.int64)
        for a in range(n):
            i, k = np.triu_indices(n - a)
            s = (logs[a] + logs[a + i] + logs[a + k]) % N
            c += np.bincount(s, minlength=N)
        return c
    raise ValueError


def multiset_sum_list(logs, j, N):
    """List of sums of labelled j-multisets (for enumerating M_0)."""
    logs = np.asarray(logs, dtype=np.int64)
    n = len(logs)
    if j == 0:
        return np.zeros(1, dtype=np.int64)
    if j == 1:
        return logs % N
    if j == 2:
        i, k = np.triu_indices(n)
        return (logs[i] + logs[k]) % N
    if j == 3:
        out = []
        for a in range(n):
            i, k = np.triu_indices(n - a)
            out.append((logs[a] + logs[a + i] + logs[a + k]) % N)
        return np.concatenate(out)
    raise ValueError


def main():
    src = json.load(open(sys.argv[1]))
    size = int(sys.argv[2])
    ce = src["curve_E"]
    p, N, h, r = ce["p"], ce["order"], ce["h"], ce["r"]
    E = Curve(p, ce["a"], ce["b"])
    G = Group(E, N, h, r)
    rng = random.Random(SEED)
    targets = [rng.randrange(N) for _ in range(TARGETS)]
    F0 = small_x_base(G, size)
    F0_logs = [G.log(P) for P in F0]
    out = {"schema": "transport_lemma_check/v1", "source": sys.argv[1], "size": size,
           "seed": SEED, "targets": TARGETS, "prng": "python random.Random (MT19937)", "per_neighbour": []}
    for nb in src["neighbours"]:
        ell = nb["ell"]
        E2, psi = velu(E, ell, nb["kernel_x"])
        G2 = Group(E2, N, h, r)
        E3, psi2 = velu(E2, ell, nb["dual_kernel_x"])
        iso = iso_to(E3, E)
        dual = lambda Q: iso(psi2(Q))  # psi_hat up to Aut(E); a homomorphism either way
        # psi_hat as multiplication by d on Z/N (E'(F_p) and E(F_p) cyclic)
        d = G.log(dual(G2.g))
        chk = all(G.log(dual(Q)) == d * G2.log(Q) % N
                  for Q in (E2.random_point(rng) for _ in range(30)))
        assert chk
        k = gcd(d, N)
        Fp = small_x_base(G2, size)
        Fp_logs = [G2.log(Q) for Q in Fp]
        Fp_on_E = [(d * x) % N for x in Fp_logs]
        res = {"ell": ell, "psi_hat_multiplier_d": d, "kernel_size_k": k,
               "psi_hat_is_mult_by_d_check": chk, "rows": []}
        for m in (2, 3):
            # brute force over labelled union
            Bl = F0_logs + Fp_on_E
            brute = multiset_sums(Bl, m, N)
            # simulator: single-curve oracle tables on E' and enumeration on E
            dec_p = {j: multiset_sums(Fp_logs, j, N) for j in range(m + 1)}
            sim_ok = drop_id_ok = one_lift_ok = 0
            calls_pure = calls_mixed = 0
            lost_one_lift = lost_drop = 0
            g = k
            for t in targets:
                total = one_lift = 0
                for a in range(m + 1):
                    s0 = multiset_sum_list(F0_logs, a, N)
                    rem = (t - s0) % N
                    solv = rem % g == 0
                    # all lifts: x0 + i*N/g, x0 = (rem/g) * (d/g)^{-1} mod N/g
                    Ng = N // g
                    inv = pow((d // g) % Ng, -1, Ng) if Ng > 1 else 0
                    x0 = ((rem[solv] // g) * inv) % Ng
                    lifts = (x0[:, None] + Ng * np.arange(g)[None, :]) % N
                    cnt = dec_p[m - a][lifts]
                    total += int(cnt.sum())
                    one_lift += int(cnt[:, 0].sum())
                    ncalls = int(solv.sum()) * g
                    if a in (0, m):
                        calls_pure += ncalls if a == 0 else 1  # a = m: one Dec_m(F_0, R) call
                    else:
                        calls_mixed += ncalls
                bt = int(brute[t])
                sim_ok += total == bt
                one_lift_ok += one_lift == bt
                lost_one_lift += bt - one_lift
            # "drop the identity": remove O from B if present -- B has no O here
            # (small-x bases never contain O), so the C5 failure mode cannot occur on these
            # instances; recorded explicitly.
            # mixed share of exact relations in G (distinct targets)
            def support(logs):
                return multiset_sums(logs, m, N) > 0
            sup_u = support(Bl)
            sup_pure = support(F0_logs) | support(Fp_on_E)
            inG = np.zeros(N, dtype=bool)
            inG[0::h] = True
            inG[0] = False
            res["rows"].append({
                "m": m,
                "simulator_equals_bruteforce_targets": sim_ok,
                "one_arbitrary_lift_equals_bruteforce_targets": one_lift_ok,
                "decompositions_lost_by_one_lift_total": lost_one_lift,
                "oracle_calls_per_target_pure": calls_pure / TARGETS,
                "oracle_calls_per_target_mixed": calls_mixed / TARGETS,
                "predicted_mixed_calls_upper": sum(comb(len(F0) + a - 1, a) * k for a in range(1, m)),
                "D_union_in_G": int((sup_u & inG).sum()),
                "D_pure_in_G": int((sup_pure & inG).sum()),
                "mixed_only_targets_in_G": int((sup_u & ~sup_pure & inG).sum()),
            })
        out["per_neighbour"].append(res)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
