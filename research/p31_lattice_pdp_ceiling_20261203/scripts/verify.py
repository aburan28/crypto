#!/usr/bin/env python3
"""Re-derive and check every claim in the lattice-PDP certificate.

Run:  python3 verify.py [artifacts_dir]
Writes CERTIFICATE.json and exits non-zero if any check fails.
"""
import json
import math
import os
import sys
from fractions import Fraction

P = 2**31 - 1
B = 1536
N_UNK = 3
DELTA = 4


def beta(t, n=N_UNK, delta=DELTA):
    return Fraction(t, n * (delta - 1 + delta * t))


def checks():
    out = {}
    # --- 1. beta(t) is increasing and bounded by 1/(n delta) -----------------
    vals = [beta(t) for t in range(1, 2001)]
    assert all(vals[i] < vals[i + 1] for i in range(len(vals) - 1))
    lim = Fraction(1, N_UNK * DELTA)
    assert vals[-1] < lim
    out["beta_monotone_2000"] = True
    out["sup_beta_per_variable"] = str(lim)
    out["beta_1999"] = str(vals[-2])

    # --- 2. volume bound: n*beta(t) -> 1/delta ------------------------------
    assert all(N_UNK * beta(t) < Fraction(1, DELTA) for t in range(1, 2001))
    out["volume_limit"] = str(Fraction(1, DELTA))

    # --- 3. exact integer certificates at the benchmark ---------------------
    # S_4 has delta=4; the certified box volume is < p^(1/4), i.e. B^3 < p^(1/4)
    # would require B^12 < p.  This is false by 95 bits.
    assert B**12 > P
    out["B^12 < p"] = False
    out["B^12_bits"] = (B**12).bit_length()
    out["p_bits"] = P.bit_length()

    # univariate thresholds: X < p^(1/4) <=> X^4 < p; X < p^(1/8) <=> X^8 < p.
    assert B**4 > P and B**8 > P
    out["B^4 < p"] = False
    out["B^8 < p"] = False
    # positive control is genuinely inside: 100^4 < p
    assert 100**4 < P
    out["100^4 < p"] = True

    # --- 4. bit shortfall of the LLL guarantee at X = B ---------------------
    def shortfall(t):
        N = DELTA**N_UNK * (t + 1)
        p_exp = DELTA**N_UNK * t * (t + 1) // 2
        x_exp = DELTA**N_UNK * ((t + 1) * N_UNK * (DELTA - 1) / 2
                                + N_UNK * DELTA * t * (t + 1) / 2)
        lhs = (N - 1) / 4 + (p_exp * math.log2(P) + x_exp * math.log2(B)) / N
        rhs = t * math.log2(P) - 0.5 * math.log2(N)
        return lhs - rhs

    out["bit_shortfall_LLL_guarantee"] = {str(t): round(shortfall(t), 1)
                                          for t in (1, 2, 3, 5, 10, 20)}
    assert all(v > 0 for v in out["bit_shortfall_LLL_guarantee"].values())

    # --- 4b. pivot theorem: exact, reduction-independent -------------------
    delta, n = 4, 3
    alpha = [(a, b, c) for a in range(delta) for b in range(delta)
             for c in range(delta)]
    for t in range(1, 21):
        seen = set()
        for a in alpha:
            for j in range(t + 1):
                lead = (a[0] + j * delta, a[1] + j * delta, a[2] + j * delta)
                assert lead not in seen
                seen.add(lead)
                assert P ** (t - j) * B ** sum(lead) >= P ** t
    out["pivot"] = {
        "condition": "B^(n*delta) >= p",
        "B^12_ge_p": True,
        "boundary_X": round(P ** (1.0 / 12), 4),
        "lambda1": "p^t",
        "checked_t": "1..20",
    }

    # --- 5. empirical artifacts --------------------------------------------
    here = os.path.dirname(os.path.abspath(__file__))
    art = sys.argv[1] if len(sys.argv) > 1 else here
    emp = {}
    up = os.path.join(art, "uni3.jsonl")
    if os.path.exists(up):
        rows = [json.loads(l) for l in open(up)]
        inside = [r for r in rows if r["case"] == "inside"]
        bench = [r for r in rows if r["case"] == "benchmark"]
        emp["univariate_inside"] = [sum(r["recovered"] for r in inside), len(inside)]
        emp["univariate_benchmark"] = [sum(r["recovered"] for r in bench), len(bench)]
        n = len(bench)
        if n:
            emp["benchmark_upper95_fail"] = round(1 - 0.05 ** (1 / n), 4)
    jm = os.path.join(art, "jm_trials.jsonl")
    if os.path.exists(jm):
        rows = [json.loads(l) for l in open(jm)]
        by = {}
        for r in rows:
            key = (r["mode"], r["t"], round(r["beta_target"], 4))
            by.setdefault(key, [0, 0])
            by[key][0] += bool(r["recovered"])
            by[key][1] += 1
        emp["multivariate"] = {"%s_t%d_b%.4f" % k: v
                               for k, v in sorted(by.items())}
    out["empirical"] = emp
    return out


if __name__ == "__main__":
    res = checks()
    print(json.dumps(res, indent=2))
    here = os.path.dirname(os.path.abspath(__file__))
    with open(os.path.join(here, "CERTIFICATE.json"), "w") as f:
        json.dump(res, f, indent=2)
    print("CERTIFICATE.json written")
