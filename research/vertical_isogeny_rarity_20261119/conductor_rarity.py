#!/usr/bin/env python3
"""Deuring-mass-weighted distribution of the Frobenius conductor over ordinary
E(F_p), p-averaged, to quantify the rarity of a large-prime VERTICAL direction.

Lead (owner's isogeny synthesis, 2026-11-19): the genuinely hard isogeny in the
ordinary world is the large-prime vertical step; but it is a poor hiding place
for a cross-stratum ECDLP gap because
  (a) its construction cost is capped at poly(f0) with f0 = [O_K : Z[pi]] <= 2*sqrt(p)
      -> rho-scale, and
  (b) random curves have small f0, so deep volcanoes at large primes are rare:
      a cross-stratum gap "could only ever concern a thin set of classes."

This script measures (b) and the empirical side of (a), with no point-counting:
for a prime p, the number of F_p-isomorphism classes of elliptic curves with
trace t (p prime, p does not divide t, t^2 < 4p; all ordinary) is the Hurwitz
class number H(4p - t^2) (Deuring / Schoof), weighting each class by 1/|Aut|.
PARI's qfbhclassno(4p - t^2) gives exactly this Deuring mass. The Frobenius
conductor is f0(t) with t^2 - 4p = d_K * f0^2, d_K the fundamental discriminant
(PARI coredisc). The curve has a vertical direction (a volcano of height >= 1) at
a prime l iff l | f0; a LARGE-prime vertical direction iff f0 has a prime factor
>= L.

Primary measure: the Deuring mass (1/|Aut|-weighted count). It equals the
uniform-over-isomorphism-classes measure up to O(1/p) corrections at j=0,1728,
and gives the clean total-mass control Sum_t H(4p - t^2) ~ 2p.

Outputs results.json. Deterministic (fixed prime selection via precprime).
"""
import cypari2, math, json, sys, time
from collections import defaultdict

pari = cypari2.Pari()

def primes_below(bound, count):
    """The `count` largest primes < bound, descending-then-sorted ascending."""
    ps = []
    x = bound - 1
    while len(ps) < count:
        q = int(pari.precprime(x))
        ps.append(q)
        x = q - 1
    return sorted(ps)

def conductor(D):
    r = pari.coredisc(D, 1)           # D = d_K * f^2, d_K fundamental
    return int(r[1]), int(r[0])       # (f0, d_K)

def factor_primes(n):
    if n == 1:
        return []
    c = pari.factor(n)[0]
    return [int(c[i]) for i in range(len(c))]

def study_prime(p):
    """Return per-p aggregates over all ordinary traces, Deuring-weighted."""
    lim = int(pari.sqrtint(4 * p))
    while lim * lim >= 4 * p:
        lim -= 1
    mass = 0.0
    mass_f0_1 = 0.0
    div_by = defaultdict(float)       # prime l -> mass with l | f0
    lpf_mass = defaultdict(float)     # largest prime factor of f0 -> mass
    max_lpf = 1                       # largest prime dividing any f0 (cost-cap check)
    f0_max = 1
    for t in range(-lim, lim + 1):
        if t % p == 0:
            continue                  # t=0: supersingular for p>3; excluded
        N = 4 * p - t * t             # = -(t^2-4p) > 0
        H = float(pari.qfbhclassno(N))
        if H == 0.0:
            continue
        D = t * t - 4 * p
        f0, dK = conductor(D)
        mass += H
        if f0 == 1:
            mass_f0_1 += H
            lpf_mass[1] += H
            continue
        pr = factor_primes(f0)
        lpf = pr[-1]
        lpf_mass[lpf] += H
        if lpf > max_lpf:
            max_lpf = lpf
        if f0 > f0_max:
            f0_max = f0
        for l in pr:
            div_by[l] += H
    return {
        "p": p,
        "mass": mass,
        "mass_f0_1": mass_f0_1,
        "div_by": {str(k): v for k, v in div_by.items()},
        "lpf_mass": {str(k): v for k, v in lpf_mass.items()},
        "max_lpf": max_lpf,
        "f0_max": f0_max,
        "sqrt_p": math.sqrt(p),
        "f0_cap_2sqrtp": 2 * math.sqrt(p),
    }

def aggregate(per_p):
    """p-average: pool Deuring mass across the primes in a scale."""
    tot = sum(r["mass"] for r in per_p)
    f0_1 = sum(r["mass_f0_1"] for r in per_p) / tot
    div = defaultdict(float)
    lpf = defaultdict(float)
    for r in per_p:
        for k, v in r["div_by"].items():
            div[int(k)] += v
        for k, v in r["lpf_mass"].items():
            lpf[int(k)] += v
    # P(l | f0) p-averaged
    p_div = {l: div[l] / tot for l in sorted(div)}
    # rarity tail: P(largest prime factor of f0 >= L)
    Ls = [5, 7, 10, 13, 20, 30, 50, 70, 100, 150, 200, 300, 500, 1000]
    tail = {L: sum(w for k, w in lpf.items() if k >= L) / tot for L in Ls}
    max_lpf = max(r["max_lpf"] for r in per_p)
    # cost-cap: does any f0 have a prime factor > 2*sqrt(p)?  (must be False)
    cap_violation = any(r["max_lpf"] > r["f0_cap_2sqrtp"] for r in per_p)
    f0max_over_sqrtp = max(r["f0_max"] / r["sqrt_p"] for r in per_p)
    return {
        "n_primes": len(per_p),
        "pooled_mass": tot,
        "mass_ratio_over_2p": tot / (2 * sum(r["p"] for r in per_p)),
        "P_f0_eq_1": f0_1,
        "P_div_by_l": {str(k): v for k, v in p_div.items()},
        "rarity_tail_P_lpf_ge_L": {str(k): v for k, v in tail.items()},
        "max_lpf_in_scale": max_lpf,
        "f0max_over_sqrtp": f0max_over_sqrtp,
        "cost_cap_violation_lpf_gt_2sqrtp": cap_violation,
    }

def direct_control(p):
    """End-to-end validation of the Deuring weighting at a small prime p:
    brute-force point-count EVERY Weierstrass model E_{a,b}: y^2 = x^3+ax+b over
    F_p, tally trace t, and check N(t) == (p-1)/2 * H(4p - t^2) (Deuring model
    count; the (p-1)/2 is the generic F_p*-orbit size of a model y^2=x^3+ax+b),
    confirming qfbhclassno is exactly the Hurwitz class count = #classes weighted
    by 1/|Aut| that appears in Deuring. j=0,1728 traces are reported separately."""
    # Legendre table
    is_sq = [False] * p
    for x in range(p):
        is_sq[(x * x) % p] = True
    Ntrace = defaultdict(int)
    for a in range(p):
        a3 = a  # coefficient
        for b in range(p):
            if (4 * a * a * a + 27 * b * b) % p == 0:
                continue  # singular
            cnt = 1  # point at infinity
            for x in range(p):
                rhs = (x * x * x + a3 * x + b) % p
                if rhs == 0:
                    cnt += 1
                elif is_sq[rhs]:
                    cnt += 2
            t = p + 1 - cnt
            Ntrace[t] += 1
    rows = []
    ok = True
    for t in sorted(Ntrace):
        if t % p == 0:
            continue
        H = float(pari.qfbhclassno(4 * p - t * t))
        pred = (p - 1) * H / 2.0
        match = abs(Ntrace[t] - pred) < 1e-9
        rows.append({"t": t, "N_models": Ntrace[t], "pred_(p-1)/2*H": pred,
                     "match": match, "special_j": t * t in (0, p, 4 * p) or False})
        # Generic (j != 0,1728) traces must match exactly; special-j may differ
        # because |Aut| in (4,6) breaks the generic orbit size.
        if not match:
            ok = False
    n_mismatch = sum(1 for r in rows if not r["match"])
    return {"p": p, "all_match_generic": n_mismatch == 0, "n_mismatch": n_mismatch,
            "n_traces": len(rows), "rows": rows}


def main():
    t0 = time.time()
    # frozen scales: (log2 bound, number of primes just below it). Three full
    # 64-prime scales form the p-averaged density backbone; two lighter larger
    # scales extend the cap/tail an extra ~2 octaves in p at modest cost.
    scales = [(16, 64), (20, 64), (24, 64), (26, 16), (28, 6)]
    if "--quick" in sys.argv:
        scales = [(16, 32), (20, 16), (24, 8)]
    out = {
        "pari_version": [int(x) for x in pari.version()],
        "scales": {},
        "notes": "Deuring-mass (1/|Aut|-weighted) measure; #classes(trace t) = H(4p - t^2).",
    }
    # End-to-end control: brute-force model counts vs (p-1)*H at small primes.
    ctrl_primes = [101] if "--quick" in sys.argv else [101, 103, 211]
    out["direct_control"] = [direct_control(p) for p in ctrl_primes]
    for c in out["direct_control"]:
        print(f"[direct control p={c['p']}] N(t)==(p-1)/2*H for all ordinary t: "
              f"{c['all_match_generic']} (mismatch {c['n_mismatch']}/{c['n_traces']})", flush=True)
    for k, n in scales:
        bound = 1 << k
        ps = primes_below(bound, n)
        per_p = [study_prime(p) for p in ps]
        agg = aggregate(per_p)
        agg["log2_bound"] = k
        agg["primes_min_max"] = [ps[0], ps[-1]]
        out["scales"][str(k)] = agg
        print(f"[2^{k}] n={n} primes [{ps[0]}..{ps[-1]}]  "
              f"massratio={agg['mass_ratio_over_2p']:.5f}  "
              f"P(f0=1)={agg['P_f0_eq_1']:.4f}  "
              f"P(lpf>=100)={agg['rarity_tail_P_lpf_ge_L']['100']:.2e}  "
              f"max_lpf={agg['max_lpf_in_scale']}  f0max/sqrtp={agg['f0max_over_sqrtp']:.3f}  "
              f"capviol={agg['cost_cap_violation_lpf_gt_2sqrtp']}", flush=True)
    out["wall_seconds"] = round(time.time() - t0, 1)
    with open("results.json", "w") as f:
        json.dump(out, f, indent=2, default=str)
    print("wrote results.json in", out["wall_seconds"], "s")

if __name__ == "__main__":
    main()
