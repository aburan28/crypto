# Rust port — current status (post-v27)

Twenty-eighth m=6-lane artifact (update to prior 21st-artifact STATUS).
Single source-of-truth status documentation for the Rust port,
mirroring what the lane-runbook shows in
`research/cuberoot_fp_m6_20261206/runs/runbook_verification.json`,
in a form that survives even when the runbook verification JSON
becomes stale.

## Tests

```
cargo test --release                       ->  14 + 8 + 1 = 23 pass (post-v25)
cargo build --release                      ->  clean
cargo clippy --release --no-deps
   --all-targets -- -D warnings             ->  clean (post-v26)
```

The 23 tests cover (post-v25):

- 6 baseline functional tests in `lib.rs` (powmod, qr_test, qr_sqrt,
  scalar_dbl_add, bsgs_log, build_factor_base).
- 5 ECC math property tests in `lib.rs` (scalar_zero, scalar_order,
  neg_and_add_infinity, scalar_k_then_neg_equals_scalar_r_minus_k,
  qr_sqrt_idempotent).
- 1 cube_root_envelope Python parity test in `lib.rs`.
- 1 cbrt_u64 basic test in `lib.rs`.
- 1 cbrt_u64 edge case test in `lib.rs`.
- 1 cube_root_envelope per-row Python parity test (7 rows × 1 = 1
  test method) in `lib.rs`.
- 8 minimal_b parity tests in `main.rs::tests` (7 per-row + 1 sanity
  sum).

## Runbook outcome (post-v27)

```
$ python3 research/cuberoot_fp_m6_20261206/src/run_runbook.py
[runbook] running factor_base_scaling (python)...
[runbook] running toy_catalog_small_B (python)...
[runbook] running toy_catalog_uniform_B (python)...
[runbook] running per_curve_dashboard (python)...
[runbook] running cost_envelope (python)...
[runbook] running decoder_baby_giant (python)...
[runbook] running rust_runner (rust_runner)...
[runbook] running python_vs_rust_comparison (python_vs_rust_comparison)...

{
  "steps_run": 8,
  "all_steps_ok": true,
  "all_outputs_present": true,
  "all_outputs_json_ok": true,
  "rust_runner": {
    "verified": 7 [pcc:unverified], "expected": 7,
    "cargo_test_passed": true,
    "clippy_passed": true,
    "elapsed_seconds": 0.79
  },
  "comparison": {
    "n_rows": 7, "n_match_verdict": 7, "n_match_decoded": 7,
    "n_match_byte_fields": 7
  }
}
```

The rust_runner step has four sequential gates (post-v27):

1. `cargo build --release`         (build clean)
2. `cargo test --release`          (14 lib + 8 bin + 1 doc-test)
3. `cargo clippy ... -- -D warnings` (zero lint warnings)
4. `./target/release/run_toy_catalog`  (7 / 7 verified_eq [pcc:unverified])

All four must pass for the runbook to declare the rust_runner step
`ok`.

## v20+v23 output-shape parity

For each of the 7 LMFDB-provenanced catalog rows, the Python and
Rust JSON outputs have **identical key sets** AND **byte-identical
values on 12 stable fields**:

```
lmfdb_label, lmfdb_trace_t,
p, a, b, r,
B, |V|,
B_min_for_|V|>=8, |V|at_B_min,
cube_root_envelope_p^1/3,
n_relations
```

Sample byte-exact match for `p=41` (after v23 fix):

```
Python: p=41 a=0 b=5 r=47, B=15, |V|=8, B_min=15, |V|at_B_min=8,
         cube_root_envelope=3
Rust:   p=41 a=0 b=5 r=47, B=15, |V|=8, B_min=15, |V|at_B_min=8,
         cube_root_envelope=3   <-- (byte-equal)
```

The v23 fix replaced a Rust-side shadowing of parameter `b` with an
explicit `b_min` binding, locking the byte-field parity in.

## Honest trajectory (artifact milestones)

- **v0** (#7087): partial, 4 / 7.
- **v3** (#7088): 7 / 7 after three bug fixes.
- **v4** (#7089): cross-language comparison report (LANG_CMP.md).
- **v5** (#7091): short-circuit 2nd-sign in BSGS for factor-base
  parity.
- **v17** (#7095): 11 unit tests + 1 doc-test; v6 single-BSGS
  attempt measured-negative.
- **v20** (#7103): output-shape parity completed.
- **v21** (this doc): STATUS.md.
- **v22** (#7105): cube_root_envelope parity (real bug fix —
  Python uses `int(round(...))`, Rust used to use `as u64`).
- **v23** (#7110): shadowing bug fix + byte-field parity check
  (real bug fix — `b` parameter shadowed by `minimal_b` destructure).
- **v24** (#7111): V23_FIX_NOTES.md companion.
- **v25** (#7113): main.rs unit tests for minimal_b parity across
  all 7 catalog rows.
- **v26** (#7116): clippy -- -D warnings clean (auto-fix + manual
  refactor of solve_anchored).
- **v27** (#7118): runbook v27 cargo clippy gate added to
  rust_runner step.

## Honest-negative record

- **HONEST_V6.md** — documented negative: v6 single-BSGS rewrite
  regressed `1.47.l` and was reverted.
- **V23_FIX_NOTES.md** — documented negative: v20-era Rust
  shadowing bug discovered and fixed.

## Open target

Lane's m=6 decomposition engine target **stays open**:
B² ≈ 9·p^{1/3} sub-cube-root decomposition oracle is the missing
`2^85` factor on campaign scale.  The toy recovers on `p ≤ 53` but
the random-6-tuple sampler blows the budget at `p = 2^128`
(trials per residual ≈ 2^106 vs budget 2^45).
