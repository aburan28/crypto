#!/usr/bin/env python3
"""Equivalence gate (AMENDMENT_LOCAL.md section 2): the follow-up variant must reproduce
the frozen binary's rows bit-identically on the deterministic fields. Orchestration only."""
import json, os, sys
H = os.path.dirname(os.path.abspath(__file__))
FIELDS = ["seed", "draw", "arm", "jclass", "a", "b", "N", "m", "t", "g", "zeta", "x_r",
          "planted", "planted_ok", "input_support", "input_degrees", "ffd", "dF", "falls",
          "hky_censored", "hky_closures", "hky_cols_last", "hky_dims_last", "hky_muladds",
          "hky_rows_reduced", "f4_inconsistent", "f4_D", "f4_degree_reached", "f4_max_rows",
          "f4_max_cols", "f4_max_nnz", "f4_muladds", "f4_steps", "f4_basis_len",
          "f4_timed_out", "f4_oversize"]
def rows(path, keep=lambda r: True):
    return {(r["draw"], r["m"], r["t"], r["arm"]): r
            for r in map(json.loads, open(path)) if keep(r)}
pairs = [
    (os.path.join(H, "../runs_f1/F2_d0.jsonl"), os.path.join(H, "runs/REPLAY_F2_d0.jsonl"),
     lambda r: True),
    (os.path.join(H, "../runs/P.jsonl"), os.path.join(H, "runs/REPLAY_P_d0.jsonl"),
     lambda r: r["draw"] == 0 and r["m"] == 2 and r["t"] in (2, 3)),
]
bad = 0; n = 0
for ref, new, keep in pairs:
    a, b = rows(ref, keep), rows(new)
    if set(a) != set(b):
        print("GATE key mismatch", ref, sorted(set(a) ^ set(b))); bad += 1; continue
    for k in a:
        n += 1
        diff = [f for f in FIELDS if a[k].get(f) != b[k].get(f)]
        if diff:
            bad += 1; print("GATE mismatch", k, diff)
print(f"GATE compared {n} rows, {bad} mismatches")
sys.exit(1 if bad or n == 0 else 0)
