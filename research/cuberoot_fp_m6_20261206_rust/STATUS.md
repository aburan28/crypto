# Rust port — current status (post-v38)

Thirty-ninth m=6-lane artifact (update to prior 28th-artifact STATUS).
Single source-of-truth status documentation for the Rust port,
mirroring what the lane-runbook shows in
`research/cuberoot_fp_m6_20261206/runs/runbook_verification.json`,
in a form that survives even when the runbook verification JSON
becomes stale.

## Tests

```
cargo build --release                      ->  clean
cargo test --release                       ->  14 + 8 + 1 = 23 pass (post-v25)
cargo clippy --release --no-deps
   --all-targets -- -D warnings            ->  clean (post-v26)
cargo fmt --check                          ->  clean (post-v32)
cargo doc --release --no-deps              ->  clean (post-v37)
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
- 8 minimal_b parity tests in `main.rs::tests` (7 per-row + 1 sanity
  sum).

## Criterion micro-benchmarks (post-v36)

```
cargo bench --bench cuberoot_fp_m6 -- --output-format bencher
   bsgs_log_F19            ~     2 ns
   cube_root_envelope_F47  ~     5 ns
   qr_sqrt_F47             ~    28 ns
   add_F19                 ~    53 ns
   cbrt_u64_u64MAX         ~    64 ns
   qr_sqrt_F53             ~    73 ns
   scalar_F19              ~   257 ns
   build_factor_base_F53   ~ 11,733 ns (~ 12 us)
```

The `--no-run` compile-only runbook gate validates the bench
harness stays compilable; full measurements live in the
developer workflow.

## Runbook outcome (post-v37)

```
$ python3 research/cuberoot_fp_m6_20261206/src/run_runbook.py
... (8 step entries, including rust_runner)
wrote .../runs/runbook_verification.json

{
  "steps_run": 8,
  "all_steps_ok": true,
  "rust_runner": {
    "verified": 7 [pcc:unverified], "expected": 7,
    "cargo_test_passed":   true,
    "clippy_passed":       true,
    "fmt_passed":          true,
    "bench_no_run_passed": true,
    "doc_passed":          true,
    "audit_passed":        true,
    "audit_skipped":       false,
    "elapsed_seconds":     2.9
  },
  "comparison": {
    "n_rows": 7, "n_match_verdict": 7, "n_match_decoded": 7,
    "n_match_byte_fields": 7
  }
}
```

The rust_runner step has **eight sequential gates** (post-v37):

1. `cargo build --release`               (build clean)
2. `cargo test --release`                 (14 lib + 8 bin + 1 doc-test)
3. `cargo clippy ... -- -D warnings`     (zero lint warnings)
4. `cargo fmt --check`                   (formatting)
5. `cargo bench --no-run`                (Criterion harness compile)
6. `cargo doc --release --no-deps`       (rustdoc clean)
7. `cargo audit --no-fetch`              (advisory-db scan; skipped
                                          if cargo-audit not on PATH)
8. `./target/release/run_toy_catalog`    (7 / 7 verified_eq [pcc:unverified])

All eight must pass for the runbook to declare the rust_runner step
`ok`.

## CI integration (post-v38)

The 8-gate runbook runs in GitHub Actions on every lane-touching PR
and on every push to `opencode/cuberoot-fp-20261206` via
`.github/workflows/m6-lane-8-gate-runbook.yml`.  Any regression
to any of the 8 gates fails the workflow at PR-time.

## Cross-toolchain portability (post-v35)

Following the v35 cross-toolchain portability fix (drop unused
`serde` direct dep, pin `rust-toolchain.toml` to channel = "stable")
the lane passes all 8 gates under both:
- Homebrew rustc 1.93.1 (Apple silicon)
- rustup-stable rustc 1.100.0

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
- **v21** (#7103): STATUS.md.
- **v22** (#7105): cube_root_envelope parity (real bug fix —
  Python uses `int(round(...))`, Rust used to use `as u64`).
- **v23** (#7110): shadowing bug fix + byte-field parity check.
- **v24** (#7111): V23_FIX_NOTES.md companion.
- **v25** (#7113): main.rs unit tests for minimal_b parity across
  all 7 catalog rows.
- **v26** (#7116): clippy -- -D warnings clean.
- **v27** (#7118): runbook v27 cargo clippy gate added to
  rust_runner step.
- **v32** (#7132): cargo fmt + runbook fmt gate.
- **v33** (#7133): RUNBOOK.md refresh.
- **v34** (#7134): README.md refresh.
- **v35** (#7135): drop unused serde + rust-toolchain.toml.
- **v36** (#7136): Criterion bench suite + runbook bench gate.
- **v37** (#7137): cargo audit gate.
- **v38** (#7138): GH Actions 8-gate workflow.
- **v39** (this doc): STATUS.md refresh to 8-gate state.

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
