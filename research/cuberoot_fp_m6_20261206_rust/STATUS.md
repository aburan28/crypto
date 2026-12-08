# Rust port — current status (post-v60)

Sixty-second m=6-lane artifact (refresh of post-v38 STATUS).
Single source-of-truth status documentation for the Rust port,
mirroring what the lane-runbook shows in
`research/cuberoot_fp_m6_20261206/runs/runbook_verification.json`,
in a form that survives even when the runbook verification JSON
becomes stale.

## Tests

```
cargo test --release --locked            ->  14 (lib) + 8 (bin) + 36 (tests/) = 58 pass
cargo build --release --locked           ->  clean
cargo clippy --release --no-deps
   --all-targets -- -D warnings           ->  clean (post-v26; verified post-v60)
cargo fmt --check                         ->  clean (post-v32)
cargo doc --release --no-deps             ->  clean (post-v37)
```

The 58 Rust tests split into 5 surfaces (post-v60):

- **`lib.rs::tests`**: 14 tests (mod tests inside lib.rs)
- **`main.rs::tests`**: 8 minimal_b parity tests (7 per-row + 1 sanity)
- **`tests/external_consume.rs`** (v42): 9 tests
- **`tests/test_aggregate_schema.rs`** (v57): 5 rust-native aggregate pinning
- **`tests/test_catalog_fixture_pinning.rs`** (v58): 7 rust-native catalog fixture pinning
- **`tests/test_catalog_convention.rs`** (v60): 3 rust-native catalog convention (uses `count_curve_order_simple`)
- **`tests/test_public_api_smoke.rs`** (v59): 12 rust-native smoke tests of public API

Additionally, the Python lane's pytest runs 25 tests (post-v46+v49+v56):
- `test_python_core.py` (v44): 11 structural tests of curve.py/solver.py
- `test_catalog_fixture.py` (v46): 7 fixture pinning
- `test_catalog_convention.py` (v49): 2 convention pinning
- `test_aggregate_schema.py` (v56): 5 aggregate pinning

**Grand total: 83 first-class tests across both languages.**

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

## Runbook outcome (post-v37; 9-step form post-v45)

```
$ python3 research/cuberoot_fp_m6_20261206/src/run_runbook.py
... (9 step entries, including rust_runner and python_unit_tests)
wrote .../runs/runbook_verification.json

{
  "steps_run": 9,
  "all_steps_ok": true,
  "rust_runner": {
    "verified": 7 [pcc:unverified], "expected": 7,
    "cargo_test_passed":   true,
    "cargo_test_count_passed":   true,   # post-v44
    "clippy_passed":       true,
    "fmt_passed":          true,
    "bench_no_run_passed": true,
    "doc_passed":          true,
    "audit_passed":        true,
    "audit_skipped":       false,
    "elapsed_seconds":     1.94
  },
  "python_unit_tests": {
    "tests_passed": 18,
    "tests_failed": 0,
    "tests_total":  18
  },
  "comparison": {
    "n_rows": 7, "n_match_verdict": 7, "n_match_decoded": 7,
    "n_match_byte_fields": 7
  }
}
```

The lane's runbook has **nine sequential steps** (post-v45):

| step                              | what it does                                     |
|-----------------------------------|--------------------------------------------------|
| `factor_base_scaling`             | Python: per-row B↔|V| sweep                     |
| `toy_catalog_small_B`             | Python: small-B toy index calculus                |
| `toy_catalog_uniform_B`           | Python: uniform-min-B toy index calculus         |
| `per_curve_dashboard`             | Python: per-curve dashboard                      |
| `cost_envelope`                   | Python: campaign cost envelope                   |
| `decoder_baby_giant`              | Python: 2-tuple decoder attempt                   |
| **`python_unit_tests`** (v45)     | Python: pytest against tests/ (post-v44)           |
| `rust_runner` (8 internal gates)  | Rust: build/test/clippy/fmt/bench/doc/audit/run   |
| `python_vs_rust_comparison`       | Cross-language byte-equality check              |

The `rust_runner` step internally runs **8 sequential gates**:

1. `cargo build --release --locked`        (build clean, **post-v54**)
2. `cargo test --release --locked`         (14 + 8 + 36 = 58 tests, post-v60)
3. `cargo clippy ... -- -D warnings`       (zero lint warnings)
4. `cargo fmt --check`                     (formatting)
5. `cargo bench --no-run`                  (Criterion harness compile)
6. `cargo doc --release --no-deps`         (rustdoc clean)
7. `cargo audit --no-fetch`                (advisory-db scan; skipped if cargo-audit not on PATH)
8. `./target/release/run_toy_catalog`      (7 / 7 verified_eq [pcc:unverified])

All eight must pass for the runbook to declare the rust_runner step `ok`.

## CI integration (post-v38)

The 8-gate runbook runs in GitHub Actions on every lane-touching PR
and on every push to `opencode/cuberoot-fp-20261206` via
`.github/workflows/m6-lane-8-gate-runbook.yml`.  Any regression
to any of the 8 gates fails the workflow at PR-time.

## CI summary (post-v52 onward)

| Surface               | pinned? | rationale                            |
|----------------------|---------|---------------------------------------|
| `Cargo.lock`         | yes (v52) | every commit captures transitive deps |
| `cargo --locked`     | yes (v54) | builds/tests use exact lockfile      |
| `rust-toolchain.toml`| yes (v35) | `channel = "stable"`                |
| `rust-version`       | 1.87    | declared in `Cargo.toml`             |
| `components`         | rustfmt + clippy | rust-toolchain.toml         |

## Cross-toolchain portability (post-v35)

Following the v35 cross-toolchain portability fix (drop unused
`serde` direct dep, pin `rust-toolchain.toml` to channel = "stable"),
the lane passes all 8 runbook gates under both:

- Homebrew rustc 1.93.1 (Apple silicon)
- rustup-stable rustc 1.100.0
- MSRV `rust-version = "1.87"` enforced

## Convert-to-rust theme (post-v60)

Every Python test in `cuberoot_fp_m6_20261206/tests/` now has a
native rust counterpart in `cuberoot_fp_m6_20261206_rust/tests/`:

| Python test                                 | Rust peer                              |
|---------------------------------------------|------------------------------------------|
| `test_python_core.py` (v44, 11 tests)        | `test_public_api_smoke.rs` (v59)       |
| `test_catalog_fixture.py` (v46, 7 tests)    | `test_catalog_fixture_pinning.rs` (v58)|
| `test_catalog_convention.py` (v49, 2 tests) | `test_catalog_convention.rs` (v60)      |
| `test_aggregate_schema.py` (v56, 5 tests)   | `test_aggregate_schema.rs` (v57)        |

The convert-to-rust theme required `cuberoot_fp_m6::count_curve_order_simple`,
ported as curve-inventory utility from `src/curve.py` (NOT the
decomposition engine, which stays OPEN).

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

The v23 fix replaced a Rust-side shadowing of parameter `b` with an
explicit `b_min` binding, locking the byte-field parity in.

## Honest trajectory (artifact milestones)

- **v0** (#7087): partial, 4 / 7.
- **v3** (#7088): 7 / 7 after three bug fixes.
- **v4-v17** (#7089-7095): tooling alignment; cross-language cmp; v6 honest-negative.
- **v20** (#7103): output-shape parity completed.
- **v22** (#7105): cube_root_envelope parity (real bug fix).
- **v23** (#7110): shadowing bug fix + byte-field parity check.
- **v24** (#7111): V23_FIX_NOTES.md companion.
- **v25** (#7113): main.rs unit tests for minimal_b parity.
- **v26** (#7116): clippy -- -D warnings clean.
- **v27** (#7118): runbook v27 cargo clippy gate added.
- **v32** (#7132): cargo fmt + runbook fmt gate.
- **v33** (#7133): RUNBOOK.md refresh.
- **v34** (#7134): README.md refresh.
- **v35** (#7135): drop unused serde + rust-toolchain.toml.
- **v36** (#7136): Criterion bench suite + runbook bench gate.
- **v37** (#7137): cargo audit gate.
- **v38** (#7138): GH Actions 8-gate workflow.
- **v39** (this artifact family): STATUS.md refresh to v38.
- **v40** (#7140): CHANGELOG.md extended through v38.
- **v41** (#7141): LANE_STATE.md refresh through v40.
- **v42** (#7153): tests/external_consume.rs.
- **v43** (#7155): MSRV + toolchain components pin.
- **v50** (#7161): CHANGELOG refresh through v43.
- **v51** (#7163): LANE_DONE.md honest post-v29 refresh.
- **v52** (#7167): Cargo.lock tracked.
- **v53** (#7170): CHANGELOG SHA cleanup + v52 row.
- **v54** (#7175): runbook cargo --locked.
- **v55** (#7189): Makefile cargo --locked consistency.
- **v56** (#7196): tests/test_aggregate_schema.py (Python aggregate pin).
- **v57** (#7200): tests/test_aggregate_schema.rs (rust-native aggregate pin).
- **v58** (#7203): tests/test_catalog_fixture_pinning.rs (rust-native fixture pin).
- **v59** (#7219): tests/test_public_api_smoke.rs (rust-native API smoke).
- **v60** (#7225): count_curve_order_simple + convention test in Rust.
- **v61** (#7230): CHANGELOG refresh through v60.
- **v62** (this doc): STATUS.md refresh through v60.

## Honest-negative record

- **HONEST_V6.md** — documented negative: v6 single-BSGS rewrite regressed `1.47.l` and was reverted.
- **V23_FIX_NOTES.md** — documented negative: v20-era Rust shadowing bug discovered and fixed.
- **v48 honest-negative side note** — algebraic-test attempt rolled back due to catalog `r` being group order (not generator order).

## Open target

Lane's m=6 decomposition engine target **stays open**:
B² ≈ 9·p^{1/3} sub-cube-root decomposition oracle is the missing
`2^85` factor on campaign scale.  The toy recovers on `p ≤ 53` but
the random-6-tuple sampler blows the budget at `p = 2^128`
(trials per residual ≈ 2^106 vs budget 2^45).
