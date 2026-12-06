# Prime-field cube-root ECDLP: end-to-end m=6 solver (2026-12-06)

End-to-end verification of the **cube-root parameter regime** for prime-field
ECDLP index calculus: time target p^{1/3+o(1)} needs an m = 6 decomposition
oracle at cost n^{1/6}; this directory runs the full pipeline at the regime's
factor-base size B = ceil(3 p^{1/6}) and recovers actual discrete logs.

Continues `research/ecdlp-ic-frontier-20261204/` (`GOAL_LOWMEM_CUBEROOT.md`,
`MITM_BENCH.md`). The frontier measured 6-sum *decomposition finding* only
(16-18 of 20 targets found, fitted exponent 0.487 = birthday). This work adds
the parts the bench did not have:

1. **Factor-base logs.** Unknowns x_P = log_G(P) for the B small-x factor-base
   points. Each decomposition of a known-log anchor [r]G (log = r) is one
   linear equation `sum x_Pi = r` over GF(n); B + slack independent equations
   determine every x_P by linear algebra.
2. **Target recovery.** For random s, decompose Q + [s]G, then
   `k = sum x_Pi - s`. Exact verification `kG == Q`.
3. **Full cost ledger.** Table build, anchor misses (counted), scans, linear
   algebra, target phase, wall time, per-phase totals — against the p^{1/6}
   oracle budget and the p^{1/3} total target.

## Files

- `cuberoot_solver.sage` — the solver (Sage; mirrors `mitm_bench.sage` curve
  family, factor base and 3+3 table construction exactly).
- `results_b*.json`, `run_b*.log` — measured ledgers and logs, one per size.
- `REPORT.md` — findings, fitted exponents, gap to the cube-root budget.

## Run

```
sage cuberoot_solver.sage --bits 28 --seed 20261206 --json-out results_b28.json
```

Bits in {20, 24, 28, 32}; curve y^2 = x^3 - 3x + 1 over the smallest
p >= 2^(bits-1) with #E(F_p) prime (same selector as the frontier bench).
Fixed seed by default for reproducibility.

## Honest scope

No PCC claim, no solver-or-speedup claim, no breakthrough. The decomposition
finder is the birthday-bounded MITM table, so the end-to-end cost is **not**
p^{1/3}; the report measures and states the gap. At toy sizes this pipeline
loses to Pollard rho by a wide margin, as the frontier's verdict predicts.
The artifact is the verified regime: scalar recovery through the m=6
parameterization, with every cost charged, including misses.
