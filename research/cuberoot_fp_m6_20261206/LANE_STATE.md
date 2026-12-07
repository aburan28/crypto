# Lane state — m=6 prime-field index calculus (cube-root ECDLP)

Forty-first m=6-lane artifact.  Refresh of the 7th-artifact LANE_STATE.md
through the current v40 state.  Single source-of-truth lane record:
what each artifact shows, what stays open, what the next lane step
should be.

## Artifact stack in main (artifacts 1 - 7, 7th-artifact retained)

Same 7 artifacts as in the prior 7th-artifact LANE_STATE.md.  They
are the Python-side foundation; subsequent artifacts 8+ extend the
Rust port side.

## Rust port stack (artifacts 12 - 40)

| Artifact | Commit     | Title                                                          |
|---------:|------------|----------------------------------------------------------------|
|  12      | 96a727890b | rust port of m=6 prime-field index calculus toy (partial, 4/7) |
|  13 (v3) | cc93acb1d4 | rust port v3 (finalized 7/7)                                   |
|  14 (v4) | 6709d8f900 | rust-vs-python comparison (LANG_CMP.md)                       |
|  15 (v5) | 76a007dcd1 | rust port v5 (short-circuit 2nd sign in BSGS)                 |
|  16      | 4b96409c53 | lane runbook v16 (dual-language, 8 steps)                     |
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
|  40 (this commit) | 53704dd01a | CHANGELOG.md extended through v38                     |

## Runbook gates (run_rust_step, post-v37/v38)

The lane's runbook runs **8 sequential gates** inside `rust_runner`:

1. `cargo build --release`
2. `cargo test --release`           (14 lib + 8 bin + 1 doc-test = 23 pass)
3. `cargo clippy --no-deps --all-targets -- -D warnings`
4. `cargo fmt --check`
5. `cargo bench --no-run`
6. `cargo doc --release --no-deps`
7. `cargo audit --no-fetch`         (skipped if cargo-audit not on PATH)
8. `./target/release/run_toy_catalog`

History of the gate stack: 4-gate (v27) -> 5-gate (v32, +fmt) ->
6-gate (v36, +bench+doc) -> 7-gate (v37, +audit) -> 8-gate (v38,
+GH Actions CI parallel).

## Standings (toy end-to-end)

- **7 / 7 verified_eq** [pcc:unverified] on 7 LMFDB-provenanced catalog
  rows.  Catalog runner completes in ~ 0.1 s on the Rust port.
- Python and Rust JSON outputs are byte-identical on 12 stable fields
  per row (post-v22 + v23 fix).
- Aggregated op totals at toy scale: factor-base 521 add / 1 742 mul;
  relations 1 948 add / 3 089 mul; LA 0 (over `F_r` via `pow`); target
  decode 302 mul.
- Toy end-to-end cost at `p ≤ 53` is dominated by relation collection
  (~ 3 k mul).

## Standings (campaign scale at `p = 2^128`)

- `B = 3·p^{1/6} = 7 926 738` (mean `|V| ≈ 4M`).
- Cube-root envelope: `B² = 9·p^{1/3} ≈ 6.3e13 ≈ 2^45`.
- Brute-force 6-SUM cost: `r ≈ 2^128`.  **Oracle speedup target**
  [pcc:unverified]: `p^{2/3} ≈ 2^85` over brute force.
- Factor-base BSGS exceeds the cube-root envelope at campaign scale
  (`|V|·√r ≈ 2^86` vs `2^43`).  Remedies (batched BSGS, ORAM) deferred.
- LA fits envelope (`|V|²·log r ≈ 2^45`).

## Honest negatives (recorded in artifacts)

- 1st artifact (#7061): target decode returned `None` for the toy on
  `y² = x³ + x + 11` over `F_29` — the random 6-tuple search hit an
  empty set.
- 3rd artifact (#7067): toy `B = 10` inflation killed four of seven
  catalog rows at `|V| < 6` — small-q QR-density noise, not a
  structural failure.
- Original toy bugs (resolved in #7070):
  - `build_factor_base(B=128)` on `p = 19` produced duplicate affine
    points (rank-degenerate LA).  Fix: cap `B ≤ p`.
  - `try_target` used `rng.sample(range(6), 6)` which returned the
    single tuple `[0..5]` every iteration.  Fix: `rng.choices(range,
    k=6)` with replacement.
- v6 single-BSGS rewrite (artifact 16): regressed `1.47.l` from
  `verified_eq` to `MISMATCH` because the recoverer's sign convention
  was inconsistent.  Reverted.  `HONEST_V6.md` captures the diagnostic.
- v23 shadowing bug (artifact 23): `let (b, _)` shadowed the curve
  parameter `b`, polluting JSON's `B` and `B_min_for_|V|>=8` fields.
  Fix: rename to `b_min`.  `V23_FIX_NOTES.md` captures the diagnostic.

## Branch / commit history

The `opencode/cuberoot-fp-20261206` branch is the canonical artifact-
assembly branch — 41 commits in linear history at this artifact.
Auto-deleted by GitHub on every merge; the runbook driver re-pushes
it after each merge.

## What stays open after these forty-one artifacts

1. Decomposition oracle at `B² ≈ p^{1/3}` (lane open target).
2. Factor-base BSGS exceeds campaign envelope (remedies deferred).
3. Campaign-scale `p = 2^128` toy run is **not** done — toy scale is
   `p ≤ 53` and is a proof-of-concept, not a scale simulation.

These are **campaign-lane** open items, separate from the per-artifact
honest negatives recorded in the artifacts themselves.

## Files in research/cuberoot_fp_m6_20261206/

- `README.md` — scope, plan, kill criteria, honest open-oracle note.
- `RFC.md` — toy math formalization.
- `RUNBOOK.md` — lane-runbook user-facing instructions.
- `LANE_DONE.md` — lane-finished signal (artifact 29).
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

## Files in research/cuberoot_fp_m6_20261206_rust/

- `README.md` — Rust port user-facing instructions.
- `STATUS.md` — single source-of-truth status (refreshed post-v38).
- `CHANGELOG.md` — chronological reference index (refreshed through v38).
- `BENCHMARKS.md` — Criterion micro-bench discography.
- `READER_NOTES.md` — bug-hunt story.
- `LANG_CMP.md` — cross-language comparison transcript.
- `HONEST_V6.md` — v6 measured-negative.
- `V23_FIX_NOTES.md` — v23 shadowing-bug fix story.
- `v5_RUST_SHORT_CIRCUIT.md` — v5 short-circuit justification.
- `Cargo.toml`, `rust-toolchain.toml` — package + toolchain pinning.
- `benches/cuberoot_fp_m6.rs` — Criterion benchmark harness.
- `src/lib.rs` — Rust port library (with `cube_root_envelope` parity helper).
- `src/main.rs` — toy catalog runner (with `main.rs::tests`).
- `src/cmp_python.py` — cross-language byte-field check.

## CI surface (post-v38)

`.github/workflows/m6-lane-8-gate-runbook.yml` re-runs the 8
sequential gates on every lane-touching PR.  Any regression to any
of the 8 gates fails the workflow at PR-time.

## Conductor summary

T-13967 covers the lane [pcc:unverified].  No additional claim files
needed unless the open decomposition engine outcome generates new
tasks.

## Lane summary in one sentence

Toy m=6 prime-field index calculus is **correct end-to-end on
LMFDB-provenanced curves at toy scale**, with a campaign-cost
envelope that names the open engine as the missing `2^85` factor.
A **Rust port** matches Python's 7 / 7 verified_eq outcomes under
`build_factor_base` v5, with the v6 revert and v23 shadowing fix
recorded as honest negatives.  The lane's reproducibility surface
includes an 8-gate runbook, Criterion micro-benchmarks, RustSec
advisory scan, and a GitHub Actions workflow that re-runs the gate
stack on every lane-touching PR.
