#!/usr/bin/env python3
"""Exact check of the pivot (leading-coordinate) lower bound.

Construction C_t: shifts x^a f^j p^(t-j), a in {0..delta-1}^n, 0<=j<=t,
lm(f) = delta*(1,...,1) with coefficient 1.  Columns are scaled by X^|m|.

Claim: every nonzero integer combination has some coordinate of absolute
value >= p^t, provided X^(n*delta) >= p.  The coordinate is the leading
monomial of the row with the largest leading monomial in the combination;
no other row can touch it (monomial order + injectivity of a -> a+j*delta).
The row (a=0, j=0) is p^t * 1, so the bound is attained: lambda_1 = p^t.

This script checks the two hypotheses exactly, for t = 1..40:
  (i)  the leading monomials a + j*delta are pairwise distinct;
  (ii) p^(t-j) * B^|a+j*delta| >= p^t for every row.
"""
import json
import math

P = 2**31 - 1
B = 1536
N_UNK = 3
DELTA = 4
ALPHA = [(a, b, c) for a in range(DELTA) for b in range(DELTA)
         for c in range(DELTA)]


def main():
    rows_out = []
    worst = None
    for t in range(1, 41):
        leads = {}
        for a in ALPHA:
            for j in range(t + 1):
                lead = (a[0] + j * DELTA, a[1] + j * DELTA, a[2] + j * DELTA)
                assert lead not in leads, ("collision", t, a, j, lead)
                leads[lead] = (a, j)
                # exact pivot value
                val = pow(P, t - j) * pow(B, sum(lead))
                assert val >= P ** t, ("pivot below p^t", t, a, j, val)
                ratio = math.log2(val) - t * math.log2(P)
                if worst is None or ratio < worst[0]:
                    worst = (ratio, t, a, j, sum(lead))
        # the constant row attains exactly p^t
        assert pow(P, t) * pow(B, 0) == P ** t
        rows_out.append({"t": t, "rows": len(leads),
                         "min_pivot_log2_over_p^t": worst[0]})
    # condition at B: B^(n*delta) >= p
    assert B ** (N_UNK * DELTA) > P
    return {"condition": "B^(n*delta) > p",
            "B^12": B ** 12,
            "B^12_bits": (B ** 12).bit_length(),
            "p": P,
            "lambda1": "p^t (attained by the constant row)",
            "hg_threshold": "p^t/sqrt(w)",
            "gap_factor": "sqrt(w)",
            "t_checked": "1..40",
            "min_pivot_log2_margin": min(r["min_pivot_log2_over_p^t"] for r in rows_out),
            "rows_at_t1": rows_out[0]["rows"],
            "rows_at_t40": rows_out[-1]["rows"]}


if __name__ == "__main__":
    print(json.dumps(main(), indent=2, default=int))
