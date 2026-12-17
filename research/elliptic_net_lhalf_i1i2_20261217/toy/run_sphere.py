#!/usr/bin/env python3
"""Stage (a): all nine toy sphere sums over the F_47[S] family, compared
with the direct F_47 oracle at S=1.  Records the denominator exponent m
and the numerator degrees needed for the e_0 / K / interpolation checks."""
import json
import time

from family import Family
from f47direct import Curve, WeightOracle, build_chain
from s5core import pdeg

p = 47
fam = Family(p, (0, 0, 0, 1, 8), [(0, 14), (25, 17)], (2, 3))
c47 = Curve(p, [0, 0, 0, 1, 8])
P, Q = (0, 14), (25, 17)
chain = build_chain(49, 3, 1)
orc = WeightOracle(c47, [P, Q], chain, 2)

results = {}
t0 = time.time()
for C in (0, 3, 6):
    for J in (0, 1, 2):
        s_dir = orc.sphere_sum(C, 1, J, 3)
        s_fam = fam.sphere_sum(C, 1, J, 3, chain)
        n, m = s_fam
        degs = [pdeg(x) for x in n]
        val1 = fam.at_one(s_fam)
        results["%d_%d" % (C, J)] = {
            "direct": s_dir, "family_at_1": val1, "m": m,
            "deg_N": degs, "match": val1 == s_dir,
        }
        print("C=%d J=%d direct=%d family=%d m=%d degN=%s (%.0fs)"
              % (C, J, s_dir, val1, m, degs, time.time() - t0), flush=True)

json.dump(results, open("sphere_results.json", "w"), indent=1)
print("done in %.1fs" % (time.time() - t0))