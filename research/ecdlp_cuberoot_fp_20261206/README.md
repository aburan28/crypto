# Prime-field cube-root ECDLP: end-to-end m=6 solver (2026-12-06)

End-to-end verification of the **cube-root parameter regime** for prime-field
ECDLP index calculus: the p^{1/3+o(1)} time target of
`research/ecdlp-ic-frontier-20261204/GOAL_LOWMEM_CUBEROOT.md` needs an
m = 6 decomposition oracle at cost n^{1/6}; this directory runs the full
pipeline at the regime's factor-base size B = ceil(3 p^{1/6}) and recovers
actual discrete logs, natively.

Continues `research/ecdlp-ic-frontier-20261204/` (`GOAL_LOWMEM_CUBEROOT.md`,
`MITM_BENCH.md`). The frontier measured 6-sum *decomposition finding* only
(16-18 of 20 targets found, fitted exponent 0.487). This work adds the parts
the bench did not have:

1. **Factor-base logs.** Unknowns x_P = log_G(P) for the B small-x points.
   Each decomposition of a known-log anchor [r]G (log = r) is one linear
   equation `sum x_Pi = r` over GF(n); relations are collected until full
   column rank B, determining every x_P by linear algebra.
2. **Target recovery.** For random s, decompose Q + [s]G, then
   `k = sum x_Pi - s`. Exact verification `kG == Q`, plus runtime order
   verification (n prime, [n]P = O, Hasse uniqueness).
3. **Full cost ledger.** Table build, anchor misses (counted), scans, linear
   algebra, target phase, wall time, per-phase totals — against the p^{1/6}
   oracle budget.

## Files

- `native/cuberoot_fp.rs` — the native solver (the deliverable; rustc -O,
  std only). Mirrors `mitm_bench.sage` curve family, factor base (smaller-y
  lift) and 3+3 table construction; `--selftest` cross-checks the FB and all
  four table sizes against the committed bench. Curve parameters frozen with
  provenance (Sage `E.order()` selector).
- `cuberoot_solver.sage`, `results_b*.json`, `run_b*.log` — prior Sage
  harness, kept as labelled historical diagnostic only (AGENTS.md
  "Implementation language: no Python"); its b32 rank-deficient attempt is
  preserved as a failure record.
- `results_native_b*.json` — native ledgers, one per size (the deliverable
  measurements).
- `REPORT.md` — findings, fitted exponents, gap to the oracle budget, and
  the ec_double defect the selftest caught.

## Run

```
cd native && rustc -O cuberoot_fp.rs -o cuberoot_fp
./cuberoot_fp --selftest                                  # FB + table cross-checks + b20 e2e
./cuberoot_fp --bits 32 --seed 20261206 --json-out ../results_native_b32.json
```

Bits in {20, 24, 28, 32}; curves frozen: y^2 = x^3 - 3x + 1 over the
smallest p >= 2^(bits-1) with #E(F_p) prime (same selector as the frontier
bench; runtime re-verifies n prime, [n]P = O, Hasse uniqueness). Fixed seed
by default for reproducibility.

## Honest scope

No PCC claim, no solver-or-speedup claim, no breakthrough, and no rho
comparison is appended (verification artifact, not a speed evaluation). The
decomposition finder is the birthday-bounded MITM table, so the end-to-end
cost is **not** p^{1/3}; the report measures and states the gap to the
p^{1/6} oracle budget (148x at 20b growing to 2,780x at 32b). The artifact
is the verified regime: native scalar recovery through the m=6
parameterization, with every cost charged, including misses.
