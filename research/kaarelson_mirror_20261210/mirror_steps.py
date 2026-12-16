#!/usr/bin/env python3
"""Iteration 14: computable mirror measurement of the Kaarelson counting-
network step growth.

The Lean-stated decomposition bound is C_k * 2^{L/k} TM2 steps per input
length L (Kaarelson 2026, Challenge.lean statement); the engine itself is
Lean-noncomputable, so this script measures the growth of the *reference
network implementation* (upstream_fast_ecdlp/scripts/network/check_network.py,
imported as a module; its `__main__` guard keeps the import side-effect-free)
and checks the growth against that envelope.

Per (L, m=2, g) the reference `best_for(L, m, g)` chooses the digit count D
minimising the cluster size P and reports `gates` = the number of gates the
network holds at that scale - the network-size proxy for decomposition steps
(one gate = one gadget contraction). This script sweeps L = 64..16384 at the
literal (g=16) and engine-scale (g=768, g=3K^8 with K=16 -> 196608 is too
heavy for topology; use g=768 and g=19683 where affordable) cluster counts,
records (gates, P, D) per L, fits the log-log growth exponent, and reports
the minimal C_k per k covering gates(L) <= C_k * 2^{L/k} over the measured
range, i.e. whether the growth is subexponential in L (p^{o(1)} shape) and
which envelope constants fit.

Toy/development tier: [pcc:unverified]; no claim beyond the table.
"""
import json
import math
import sys
from pathlib import Path

NET = Path("/home/adamburan/work/crypto/research/prime_cube_threshold_20261207/"
           "upstream_fast_ecdlp/scripts/network")
sys.path.insert(0, str(NET))
import check_network as cn  # noqa: E402  (import-safe: __main__ guarded)

LS = [64, 256, 1024, 4096, 16384]
GS = [16, 768]
KS = [1, 2, 4, 8, 16]

rows = []
for g in GS:
    for L in LS:
        try:
            cs, D, par, ng = cn.best_for(L, 2, g)
        except Exception as exc:  # record, never drop
            rows.append({"g": g, "L": L, "error": repr(exc)})
            continue
        rows.append({"g": g, "L": L, "gates": cs["gates"], "P": cs["P"],
                     "D": D, "maxgate": cs.get("maxgate")})

ok = [r for r in rows if "gates" in r]
out = {"rows": rows, "envelopes": {}, "exponents": {}}

for g in GS:
    sub = [r for r in ok if r["g"] == g]
    if len(sub) < 3:
        continue
    # log-log growth exponent over the measured range
    (L1, g1), (L2, g2) = (sub[0]["L"], sub[0]["gates"]), (sub[-1]["L"], sub[-1]["gates"])
    exp = (math.log(g2) - math.log(g1)) / (math.log(L2) - math.log(L1))
    out["exponents"][f"g{g}"] = exp
    for k in KS:
        # minimal C_k covering all rows: max over rows of gates / 2^{L/k}
        c = max(math.exp2(math.log2(r["gates"]) - r["L"] / k) for r in sub)
        out["envelopes"][f"g{g}_k{k}"] = c

print(json.dumps({"exponents": out["exponents"],
                  "envelopes": {k: round(v, 6) for k, v in
                                out["envelopes"].items()}}, indent=1))
for r in rows:
    print(r)

Path("mirror_network_growth.json").write_text(json.dumps(out, indent=1))
