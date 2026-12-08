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
  std only). Mirrors `mitm_bench.sage` curve family and factor-base lift;
  `--selftest` cross-checks the FB and all four frontier-B table sizes
  against the committed bench. Default factor-base policy since the
  2026-12-06 sweep: `B = round(1.9 p^0.221)` (`--fb-size` overrides;
  `REPORT.md` "B-policy ratchet" carries the cost chain and limits).
- `sweep_20261206/` — the 18 B-sweep ledgers behind the policy fit.
- `cuberoot_solver.sage`, `results_b*.json`, `run_b*.log` — prior Sage
  harness, kept as labelled historical diagnostic only (AGENTS.md
  "Implementation language: no Python"); its b32 rank-deficient attempt is
  preserved as a failure record.
- `results_native_b*.json` — v1 native ledgers (frontier B = 3p^{1/6}).
- `results_native_v1w_b*.json` — matched control: frontier B through the
  current harness with LA/echelon ops charged (EC-adds reproduce v1).
- `results_native_v2_b*.json` — v2 native ledgers (policy B; the ratchet
  step).
- `REPORT.md` — findings, fitted exponents, gap to the oracle budget, the
  B-policy ratchet, and the ec_double defect the selftest caught.

## Run

```
cd native && rustc -O cuberoot_fp.rs -o cuberoot_fp
./cuberoot_fp --selftest                                  # FB + table cross-checks + b20 e2e
./cuberoot_fp --bits 32 --seed 20261206 --json-out ../results_native_v2_b32.json
./cuberoot_fp --bits 32 --fb-size 108 --seed 20261206     # frontier-B control
```

Bits in {20, 24, 28, 32}; curves frozen: y^2 = x^3 - 3x + 1 over the
smallest p >= 2^(bits-1) with #E(F_p) prime (same selector as the frontier
bench; runtime re-verifies n prime, [n]P = O, Hasse uniqueness). Fixed seed
by default for reproducibility.

## Honest scope

No PCC claim, no solver-or-speedup claim, no breakthrough, and no rho
comparison is appended (verification artifact + parameter ratchet, not a
performance evaluation against rho). The B-policy ratchet cut measured cold
cost 2.2-4.9x (EC adds) over the frontier-B pipeline at the same seed, with
anchor misses driven to zero, but the pipeline exponent stays above the
p^{1/3} objective (0.586 fitted over 2^20..2^32) and table memory grows
(~p^{0.66}); the p^{1/3} goal remains blocked on the m-sum decomposition
oracle at cost n^{1/6}. Every cost is charged, including misses and
linear algebra.
