# Prime-field cube-root ECDLP: m=6 index-calculus toy (post-doctorate refresh)

Seventy-seventh m=6-lane artifact.  README.md was last touched
at v1 (the very first artifact of the lane).  After 76
subsequent artifacts the file's structure description,
list of scripts, path conventions, and runbook reference
are all wildly stale; a new contributor reading v1 would
be misled about the lane's actual code layout and harness.

This commit refreshes README.md to its post-v74 / post-v76
state -- the runbook is now 9 steps with 8 internal rust
gates, all tracked, all green on a fresh GH Actions
checkout.

## What this is

This lane branch `opencode/cuberoot-fp-20261206` builds an
end-to-end toy of the m=6 prime-field index calculus on
ordinary curves over `F_p`:

- **Curve family.**  `E : y² = x³ + a·x + b` over `F_p`.
  Toy uses 7 LMFDB-provenanced catalog rows at `p ≤ 53`.
  All 7 recover `kT` via the m=6 toy algorithm; all
  verified_eq [pcc:unverified] = 7/7 in runbook output
  (post-v23 byte-level parity, post-v29 stable state).
- **Factor base.**  `V = { P ∈ E(F_p) : x(P) < B }`.  Toy uses
  `B = 10` initially; campaign script `toy_catalog_uniform.py`
  sweeps per-row until `|V| >= 8` and records B-min
  (post-v50, see `TOY_SCALING.md`, `UNIFORM_RUN.md`).
- **Relation collection.**  Random 6-sums:  generate
  `R = Q₁ + … + Q₆` with `Qᵢ ∈ V`, test whether `R ∈ V`.
  Each random walk attempts a multiplication; each
  successful relation adds an addition.
- **Linear algebra.**  Solve the linear system over `F_r`
  (toy: dense Gaussian elimination; campaign: Wiedemann).
- **Target recovery.**  Decoder baby-giant on 2-tuples
  (`run_decoder_baby_giant.py`, honest-negative at v11:
 100x slower than brute force at `p = 2^128`).
- **Cross-language parity.**  Python and Rust ports produce
  byte-identical output on 12 stable JSON fields per row
  (post-v22 cube_root_envelope parity fix + post-v23
  shadowing bug fix; preserved through v60).

## What the lane proves (post-v29 algorithm completion)

The m=6 prime-field index calculus toy correctly recovers
the discrete logarithm on all 7 LMFDB-provenanced catalog
curves at `p ≤ 53` (toy scale), reproducibly, in **Python and
Rust**, byte-equal on 12 fields.  See
`research/cuberoot_fp_m6_20261206/LANE_DONE.md` (v64) for
the honest post-v29 record.

## What the lane does NOT prove (open target)

The **decomposition oracle** — the sub-cube-root decoder of
size-6 random 6-tuple accumulation — is the missing piece.
At campaign scale `p = 2^128`:
- Cube-root envelope:  `B² ≈ 9·p^{1/3} ≈ 2^45`.
- Factor-base BSGS exceeds envelope (`|V|·√r ≈ 2^86`
  vs `2^43`); remedies (batched BSGS, ORAM) deferred.
- Brute-force 6-SUM cost `r ≈ 2^128`; oracle target
  [pcc:unverified] `p^{2/3} ≈ 2^85` over brute force.
- LA fits envelope (`|V|²·log r ≈ 2^45`).

Future algorithmic work pivots to a sibling branch
(`/cuberoot_fp_m6_engine_<date>/`) for the open
decomposition-engine target.  See
`research/cuberoot_fp_m6_20261206/OPEN_TARGET.md`,
`research/cuberoot_fp_m6_20261206/DECODER_BG.md`, and the
`research/prime_ic_program_20261029/` program-branch
decisions for context.

## Repository structure (latent in `research/cuberoot_fp_m6_20261206/`)

```
README.md                    -- this file (was stale; refreshed post-v74)
RUNBOOK.md                   -- runbook user instructions (refreshed v76)
LANE_DONE.md                 -- engineering-arc summary (refreshed v64)
LANE_STATE.md                -- chronological artifact stack (refreshed v63)
RFC.md                       -- toy math formalization (v9)
OPEN_TARGET.md               -- decomposition-engine open-target brief (v8)
LMFDB_NOTES.md               -- provenance + query used; toy verification table
TOY_SCALING.md               -- per-row sweep + Chernoff campaign analysis
UNIFORM_RUN.md               -- uniform-B catalog runner (toy bug-fix history)
COST_ENVELOPE.md             -- toy -> campaign cost projection
DASHBOARD.md                 -- per-curve cost-dashboard description
DECODER_BG.md                -- baby-giant decoder attempt (v11 honest-negative)
cost_ledger.md               -- op-count cost ledger

src/                         -- Python harness (all paths relative post-v69)
  curve.py                   -- toy curve arithmetic, group order, QR sqrt
  solver.py                  -- factor base, BSGS, build/relation/decoder
  run_scaling.py             -- factor-base scaling sweep
  run_toy_catalog.py         -- small-B=10 toy index calculus
  run_toy_catalog_uniform.py -- uniform-min-B toy index calculus
  run_per_curve_dashboard.py -- per-curve cost dashboard
  run_cost_envelope.py       -- campaign-scale cost envelope projection
  run_decoder_baby_giant.py  -- 2-tuple decoder attempt (v11)
  run_runbook.py             -- 9-step dual-language reproduction (post-v45)
  verify_catalog.py          -- standalone catalog verification utility
  cmp_python.py              -- Python<->Rust cross-language comparison

runs/                        -- JSON outputs and runbook_verification.json
tests/                       -- 25 Python pytest across 4 files
                               (test_python_core.py v44,
                                test_catalog_fixture.py v46,
                                test_catalog_convention.py v49,
                                test_aggregate_schema.py v56)

research/cuberoot_fp_m6_20261206_rust/   -- Rust port (separate crate)
  STATUS.md                  -- single source-of-truth status (refreshed v62)
  CHANGELOG.md               -- chronological reference index (refreshed v61)
  BENCHMARKS.md              -- Criterion micro-bench discography (post-v36)
  READER_NOTES.md            -- bug-hunt story
  LANG_CMP.md                -- cross-language comparison transcript
  HONEST_V6.md               -- v6 measured-negative
  V23_FIX_NOTES.md           -- v23 shadowing-bug fix story
  v5_RUST_SHORT_CIRCUIT.md   -- v5 short-circuit justification
  README.md                  -- Rust port user instructions
  Cargo.toml, rust-toolchain.toml, Cargo.lock (post-v52 tracked)
  benches/                   -- Criterion harness
  src/lib.rs                 -- Rust library (cbrt_u64, count_curve_order_simple)
  src/main.rs                -- toy catalog runner
  tests/                     -- 58 Rust tests across 7 surfaces
                               (lib.rs::tests 14, main.rs::tests 8,
                                external_consume 9,
                                test_public_api_smoke 12,
                                test_aggregate_schema 5,
                                test_catalog_fixture_pinning 7,
                                test_catalog_convention 3)
```

## How to reproduce the lane

```bash
# Local:
python3 research/cuberoot_fp_m6_20261206/src/run_runbook.py

# CI:  .github/workflows/m6-lane-8-gate-runbook.yml re-runs the
# runbook's 9-step flow on every lane PR.  Post-v66-v74 the workflow
# is fully clean (auto-merge succeeds without admin override).
```

The runbook is the single source of reproducibility.  `RUNBOOK.md`
details every step.

## Tests count (post-v60 conversions)

| Surface                                            | Count |
|---------------------------------------------------|------:|
| Python pytest (4 files)                            |  25   |
| Rust lib.rs::tests                                 |  14   |
| Rust main.rs::tests                                |   8   |
| Rust `tests/external_consume.rs` (v42)            |   9   |
| Rust `tests/test_public_api_smoke.rs` (v59)       |  12   |
| Rust `tests/test_aggregate_schema.rs` (v57)       |   5   |
| Rust `tests/test_catalog_fixture_pinning.rs` (v58)|   7   |
| Rust `tests/test_catalog_convention.rs` (v60)     |   3   |
| **Grand total**                                    |**83** |

Every Python test has a native rust counterpart.  All 83
pass locally; all 83 pass on a fresh GH Actions checkout.

## Pointer index

- `LANE_DONE.md` (v64) -- engineering-arc summary.
- `LANE_STATE.md` (v63) -- chronological artifact stack.
- `RUNBOOK.md` (v76) -- 9-step runbook user instructions.
- `research/cuberoot_fp_m6_20261206_rust/STATUS.md` (v62) --
  single source-of-truth status for the rust port.
- `research/cuberoot_fp_m6_20261206_rust/CHANGELOG.md` (v61) --
  chronological reference index of rust-port commits.
- `docs/session-logs/2026-12-07.md` (v75) -- canonical project
  session log.

## Honest scope (per `LANE_DONE.md` v51, refined v64)

The lane's *algorithmic* core has been complete since v23
(post-v29 "lane done" + post-v51 "honest post-v29 refresh").
The *engineering* arc continued shipping polish through v76
and may continue, but each new artifact must justify itself
against diminishing-returns.  Future algorithmic work
belongs on a sibling lane branch.
