# Lane state — m=6 prime-field index calculus (cube-root ECDLP)

Sixty-third m=6-lane artifact.  Refresh of the post-v40 (PR #7141)
LANE_STATE.md through the current v62 state.  Single source-of-truth
lane record: what each artifact shows, what stays open, what the
next lane step should be.

## Artifact stack in main (artifacts 1 - 7, the Python-side foundation)

Same 7 artifacts as in the prior 7th-artifact LANE_STATE.md:
toy end-to-end solver, LMFDB catalog + anchored LA, factor-base
scaling note, uniform-B catalog + toy bug fixes, campaign cost
envelope, per-curve dashboard.  These were the Python-lane
foundation; artifacts 8+ extend work on both sides.

## Rust port stack (artifacts 12 - 62)

| Artifact | Commit     | Title                                                          |
|---------:|------------|----------------------------------------------------------------|
|  12      | 96a727890b | rust port of m=6 prime-field index calculus toy (partial, 4/7) |
|  13 (v3) | cc93acb1d4 | rust port v3 (finalized 7/7)                                   |
|  14 (v4) | 6709d8f900 | rust-vs-python comparison (LANG_CMP.md)                       |
|  15 (v5) | 76a007dcd1 | rust port v5 (short-circuit 2nd sign in BSGS)                 |
|  16      | 4b96409c53 | lane runbook v16 (dual-language, 7 steps)                     |
|  17      | 6cf3671b3f | rust port v17 (5 ECC-math tests + v6 honest-negative)        |
|  20      | 403d9d86cf | rust port v20 (output shape parity with python)               |
|  21      | a46b52316a | rust port v21 (STATUS.md)                                     |
|  22      | f0fe291505 | rust port v22 (cube_root_envelope parity bug fix)             |
|  23      | 2c8e19ef7d | rust port v23 (shadowing bug fix + byte-field parity check)   |
|  24      | a5547ee447 | rust port v24 (V23_FIX_NOTES.md + session-log catch-up)       |
|  25      | 89920fe71a | rust port v25 (main.rs unit tests for minimal_b parity)       |
|  26      | a65a6e4e0c | rust port v26 (clippy -- -D warnings clean)                  |
|  27      | 032f8a9842 | runbook v27 (cargo clippy gate added to rust_runner)         |
|  28      | 2dd4177d5c | rust port v28 (STATUS.md refresh to v27)                     |
|  29      | 47d772c19e | lane done v29 (LANE_DONE.md declares completion)             |
|  30      | 6c914a1d3e | lane session-log catch-up                                     |
|  31      | fffd369c05 | CHANGELOG.md (chronological reference index)                 |
|  32      | a3cf48d0d2 | cargo fmt + runbook fmt-check gate                           |
|  33      | ce2db755ea | RUNBOOK.md refresh                                            |
|  34      | 315793da3f | README.md refresh to v32                                     |
|  35      | 5428bd701f | drop unused serde + rust-toolchain.toml                       |
|  36      | 5e60370dfc | Criterion bench suite + runbook bench_no_run gate             |
|  37      | 1e9a772eca | cargo audit gate (RustSec advisory scan)                      |
|  38      | 9240db5c21 | GH Actions 8-gate workflow                                    |
|  39      | 41347da2ef | STATUS.md refresh to v38                                     |
|  40      | 53704dd01a | CHANGELOG.md extended through v38                            |
|  41      | 102ab36954 | LANE_STATE.md refresh through v40 (this document's parent)     |
|  42      | fa16e6bb07 | tests/external_consume.rs (downstream-crate smoke tests)       |
|  43      | 1879d20429 | MSRV = 1.87; toolchain components pin                        |
|  50      | 961cb5e754 | CHANGELOG refresh through v43                                |
|  51      | 7b79c5ae13 | LANE_DONE.md honest post-v29 refresh                          |
|  52      | e0454dd078 | Cargo.lock now tracked (run-to-run reproducibility)          |
|  53      | 46a794ca70 | CHANGELOG SHA cleanup + v52 row                              |
|  54      | f7a42e4e5f | runbook cargo --locked after Cargo.lock tracked              |
|  55      | c46a9b578b | Makefile cargo --locked consistency                          |
|  56      | 973e5fdbf8 | tests/test_aggregate_schema.py (Python aggregate pin)        |
|  57      | ed439c8105 | tests/test_aggregate_schema.rs (rust-native aggregate pin)   |
|  58      | d0a06b9def | tests/test_catalog_fixture_pinning.rs (rust-native fixture)  |
|  59      | fdbcb09565 | tests/test_public_api_smoke.rs (rust-native lib API)          |
|  60      | ed468bc014 | cuberoot_fp_m6::count_curve_order_simple + convention test  |
|  61      | 0f1f1a03b4 | CHANGELOG refresh through v60                                |
|  62      | 31a25b2bbd | STATUS.md refresh through v60                                |

## Runbook gates (post-v37, post-v45 9-step form, post-v54 --locked)

The lane's runbook runs **9 sequential steps**; the `rust_runner`
step internally runs **8 sequential gates**:

### 9 outer steps

| step                              | what it does                                     |
|-----------------------------------|--------------------------------------------------|
| `factor_base_scaling`             | Python: per-row B↔|V| sweep                     |
| `toy_catalog_small_B`             | Python: small-B toy index calculus                |
| `toy_catalog_uniform_B`           | Python: uniform-min-B toy index calculus         |
| `per_curve_dashboard`             | Python: per-curve dashboard                      |
| `cost_envelope`                   | Python: campaign cost envelope                   |
| `decoder_baby_giant`              | Python: 2-tuple decoder attempt                   |
| **`python_unit_tests`** (v45)     | Python: pytest against tests/                    |
| `rust_runner` (8 internal gates)  | Rust: build/test/clippy/fmt/bench/doc/audit/run   |
| `python_vs_rust_comparison`       | Cross-language byte-equality check              |

### 8 internal gates (post-v54 --locked)

1. `cargo build --release --locked`        (build clean)
2. `cargo test --release --locked`         (14 + 8 + 36 = 58 tests, post-v60)
3. `cargo clippy --release --no-deps --all-targets -- -D warnings`
4. `cargo fmt --check`                     (formatting)
5. `cargo bench --no-run`                  (Criterion harness compile)
6. `cargo doc --release --no-deps`         (rustdoc clean)
7. `cargo audit --no-fetch`                (advisory-db scan; skipped if cargo-audit not on PATH)
8. `./target/release/run_toy_catalog`      (7 / 7 verified_eq [pcc:unverified])

History of the gate stack: 4-gate (v27) -> 5-gate (v32, +fmt) ->
6-gate (v36, +bench+doc) -> 7-gate (v37, +audit) -> 8-gate (v38,
+GH Actions CI parallel).  Post-v54 all build/test calls add
`--locked` so the runbook enforces the post-v52 tracked Cargo.lock.

## Standings (toy end-to-end)

- **7 / 7 verified_eq** [pcc:unverified] on 7 LMFDB-provenanced catalog
  rows.  Catalog runner completes in ~ 0.1 s on the Rust port.
- Python and Rust JSON outputs are byte-identical on 12 stable fields
  per row (post-v22 + v23 fix).
- Aggregated op totals at toy scale: factor-base 521 add / 1 742 mul;
  relations 1 948 add / 3 089 mul; LA 0 (over `F_r` via `pow`);
  target decode 302 mul.
- Toy end-to-end cost at `p ≤ 53` is dominated by relation collection
  (~ 3 k mul).
- Byte-equal cross-language parity confirmed at PR-time by the
  `python_vs_rust_comparison` runbook step.

## Standings (campaign scale at `p = 2^128`)

- `B = 3·p^{1/6} = 7 926 738` (mean `|V| ≈ 4M`).
- Cube-root envelope: `B² = 9·p^{1/3} ≈ 6.3e13 ≈ 2^45`.
- Brute-force 6-SUM cost: `r ≈ 2^128`.  **Oracle speedup target**
  [pcc:unverified]: `p^{2/3} ≈ 2^85` over brute force.
- Factor-base BSGS exceeds the cube-root envelope at campaign scale
  (`|V|·√r ≈ 2^86` vs `2^43`).  Remedies (batched BSGS, ORAM) deferred.
- LA fits envelope (`|V|²·log r ≈ 2^45`).

## Honest negatives (recorded in artifacts)

- **1st artifact** (#7061): target decode returned `None` for the toy on
  `y² = x³ + x + 11` over `F_29` — the random 6-tuple search hit an
  empty set.
- **3rd artifact** (#7067): toy `B = 10` inflation killed four of seven
  catalog rows at `|V| < 6` — small-q QR-density noise, not a
  structural failure.
- **Original toy bugs** (resolved in #7070):
  - `build_factor_base(B=128)` on `p = 19` produced duplicate
    affine points (rank-degenerate LA).  Fix: cap `B ≤ p`.
  - `try_target` used `rng.sample(range(6), 6)` which returned the
    single tuple `[0..5]` every iteration.  Fix: `rng.choices(range,
    k=6)` with replacement.
- **v6 single-BSGS rewrite** (artifact 16): regressed `1.47.l` from
  `verified_eq` to `MISMATCH` because the recoverer's sign convention
  was inconsistent.  Reverted.  `HONEST_V6.md` captures the diagnostic.
- **v23 shadowing bug** (artifact 23): `let (b, _)` shadowed the curve
  parameter `b`, polluting JSON's `B` and `B_min_for_|V|>=8` fields.
  Fix: rename to `b_min`.  `V23_FIX_NOTES.md` captures the diagnostic.
- **v48 algebraic-test attempt** rolled back: 12 of 16 tests failed
  because the catalog's `r` is the *group order*, not the
  *generator order*.  Codified as v49/v50/v60 pin tests.

## Branch / commit history

The `opencode/cuberoot-fp-20261206` branch is the canonical artifact-
assembly branch — **63 commits** in linear history at this artifact.
Auto-deleted by GitHub on every merge; the runbook driver re-pushes
it after each merge.

## What stays open after these sixty-two artifacts

1. Decomposition oracle at `B² ≈ p^{1/3}` (lane open target).
2. Factor-base BSGS exceeds campaign envelope (remedies deferred).
3. Campaign-scale `p = 2^128` toy run is **not** done — toy scale is
   `p ≤ 53` and is a proof-of-concept, not a scale simulation.
4. Algebraic strong-claim tests on the catalog (e.g.,
   `scalar(r, G) == None`) are NOT pin-able in general because
   the catalog's `r` is *group order*, not *generator order*
   (v48 honest-negative observation).

These are **campaign-lane** open items, separate from the
per-artifact honest negatives recorded in the artifacts themselves.

## Files in research/cuberoot_fp_m6_20261206/

- `README.md` — scope, plan, kill criteria, honest open-oracle note.
- `RFC.md` — toy math formalization.
- `RUNBOOK.md` — lane-runbook user-facing instructions.
- `LANE_DONE.md` — lane-finished signal (artifact 29, refreshed in v51).
- `LANE_STATE.md` — this document.
- `LMFDB_NOTES.md` — provenance + query used; toy verification table.
- `TOY_SCALING.md` — per-row sweep + Chernoff campaign analysis.
- `UNIFORM_RUN.md` — uniform-B catalog runner report (toy bug fixes).
- `COST_ENVELOPE.md` — toy → campaign cost projection.
- `DASHBOARD.md` — per-curve dashboard description.
- `OPEN_TARGET.md` — decomposition-engine open-target brief.
- `cost_ledger.md` — op-count cost ledger.
- `src/` — Python scripts (curve.py, solver.py, run_*.py, etc.).
- `runs/` — JSON outputs of every artifact's script.
- `tests/` — Python pytest suite (v44, v46, v49, v56): 25 tests.

## Files in research/cuberoot_fp_m6_20261206_rust/

- `README.md` — Rust port user-facing instructions.
- `STATUS.md` — single source-of-truth status (refreshed v62).
- `CHANGELOG.md` — chronological reference index (refreshed v61).
- `BENCHMARKS.md` — Criterion micro-bench discography (post-v36).
- `READER_NOTES.md` — bug-hunt story.
- `LANG_CMP.md` — cross-language comparison transcript.
- `HONEST_V6.md` — v6 measured-negative.
- `V23_FIX_NOTES.md` — v23 shadowing-bug fix story.
- `v5_RUST_SHORT_CIRCUIT.md` — v5 short-circuit justification.
- `Cargo.toml`, `rust-toolchain.toml`, `Cargo.lock` (post-v52 tracked).
- `benches/cuberoot_fp_m6.rs` — Criterion benchmark harness (v36).
- `src/lib.rs` — Rust port library (with `cube_root_envelope` parity helper, v22,
  and `count_curve_order_simple`, v60).
- `src/main.rs` — toy catalog runner (with `main.rs::tests`).
- `src/cmp_python.py` — cross-language byte-field check.
- `tests/` — Rust integration suite (v42, v57, v58, v59, v60): 36 tests.

## Tests — total count

| Lane surface                                            | Count           |
|---------------------------------------------------------|-----------------|
| Python pytest (4 files: v44, v46, v49, v56)             | 25              |
| Rust lib.rs::tests                                       | 14              |
| Rust main.rs::tests                                      |  8              |
| Rust tests/external_consume.rs  (v42)                    |  9              |
| Rust tests/test_public_api_smoke.rs  (v59)              | 12              |
| Rust tests/test_aggregate_schema.rs  (v57)              |  5              |
| Rust tests/test_catalog_fixture_pinning.rs  (v58)       |  7              |
| Rust tests/test_catalog_convention.rs  (v60)            |  3              |
| **Total**                                               | **83**           |

## CI surface (post-v38)

`.github/workflows/m6-lane-8-gate-runbook.yml` re-runs the 8
sequential rust-port gates on every lane-touching PR.  Any regression
to any of the 8 gates fails the workflow at PR-time.  The
post-v45 python_unit_tests step is part of the lane-runbook flow,
not the GH Action workflow; CI mirrors via `make all` or
`python3 src/run_runbook.py` invoke both.

## Conductor summary

T-13967 covers the lane [pcc:unverified].  No additional claim files
needed unless the open decomposition engine outcome generates new
tasks.
