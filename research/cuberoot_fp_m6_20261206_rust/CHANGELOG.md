# CHANGELOG — Rust port m=6

Eighty-fourth m=6-lane artifact.  Chronological changelog of the
Rust port subdirectory's commits since `opencode/cuberoot-fp-20261206`
was established in December 2026.  Refreshed from v61 to v83.

## Commit history

| Artifact | Commit  | Title                                                         |
|---------:|---------|---------------------------------------------------------------|
|  v0 (12) | 96a727890b | rust port of m=6 prime-field index calculus toy (partial, 4/7) |
|  v3 (13) | cc93acb1d4 | rust port v3 (finalized 7/7)                                   |
|  v4 (14) | 6709d8f900 | rust-vs-python comparison (LANG_CMP.md)                       |
|  v5 (15) | 76a007dcd1 | rust port v5 (short-circuit 2nd sign in BSGS)                 |
|  v17     | 6cf3671b3f | rust port v17 (5 ECC-math tests + v6 negative log)            |
|  v20     | 403d9d86cf | rust port v20 (output shape parity with python)               |
|  v21     | a46b52316a | rust port v21 (STATUS.md)                                    |
|  v22     | f0fe291505 | rust port v22 (cube_root_envelope parity bug fix)             |
|  v23     | 2c8e19ef7d | rust port v23 (shadowing bug fix + byte-field parity check)   |
|  v24     | a5547ee447 | rust port v24 (V23_FIX_NOTES.md)                             |
|  v25     | 89920fe71a | rust port v25 (main.rs unit tests for minimal_b parity)       |
|  v26     | a65a6e4e0c | rust port v26 (clippy -- -D warnings clean)                  |
|  v27     | 032f8a9842 | runbook v27 (cargo clippy gate added to rust_runner)         |
|  v28     | 2dd4177d5c | rust port v28 (STATUS.md refresh to v27)                     |
|  v29     | 47d772c19e | lane done (LANE_DONE.md on lane top-level)                   |
|  v30     | 6c914a1d3e | lane session-log catch-up                                    |
|  v31     | fffd369c05 | CHANGELOG.md first authored                                  |
|  v32     | a3cf48d0d2 | cargo fmt + runbook fmt-check gate                           |
|  v33     | ce2db755ea | RUNBOOK.md refresh (top-level)                                |
|  v34     | 315793da3f | README.md refresh to v32                                     |
|  v35     | 5428bd701f | drop unused serde + rust-toolchain.toml                       |
|  v36     | 5e60370dfc | Criterion bench suite + runbook bench_no_run gate             |
|  v37     | 1e9a772eca | cargo audit gate (RustSec advisory scan)                      |
|  v38     | 9240db5c21 | GH Actions 8-gate workflow                                    |
|  v39     | 41347da2ef | STATUS.md refresh to v38                                     |
|  v40     | 53704dd01a | CHANGELOG.md extended through v38                            |
|  v42     | fa16e6bb07 | tests/external_consume.rs (downstream-crate smoke tests)    |
|  v43     | 1879d20429 | MSRV = 1.87; toolchain components pin                        |
|  v50     | 961cb5e754 | CHANGELOG refresh through v43                                |
|  v52     | e0454dd078 | Cargo.lock now tracked (run-to-run reproducibility)          |
|  v53     | 46a794ca70 | CHANGELOG SHA cleanup + v52 row                              |
|  v54     | f7a42e4e5f | runbook cargo --locked after Cargo.lock tracked              |
|  v55     | c46a9b578b | Makefile cargo --locked consistency                          |
|  v57     | ed439c8105 | tests/test_aggregate_schema.rs (rust-native aggregate pin)   |
|  v58     | d0a06b9def | tests/test_catalog_fixture_pinning.rs (rust-native fix pin)|
|  v59     | fdbcb09565 | tests/test_public_api_smoke.rs (rust-native lib surface)    |
|  v60     | ed468bc014 | rust port `count_curve_order_simple` + convention test      |
|  v62     | b31a25b2bbd | STATUS.md refresh (single-source-of-truth status)             |
|  v66     | 09b2de455a | workflow fix: drop `cargo audit --fetch` (cargo-audit ^0.21 ABI) |
|  v67     | b7e7191158 | runbook.exe propagates failure to script exit code           |
|  v68     | dd129ca956 | runbook prints per-step diagnostic stderr on failure           |
|  v69     | 83a4b312ab | hardcoded absolute paths -> relative paths (src/main.rs + 7 .py) |
|  v70     | fb5b07c4bc | runbook drops `--no-fetch` from cargo audit                  |
|  v71     | 36d58e8c9f | bump diagnostic truncation 120 -> 600 chars                  |
|  v72     | bc89ff162c | surface first failing cargo-gate stderr in rust_runner        |
|  v73     | cce0cd7460 | `cbrt_u64` clippy lint fix (.map_or(_,_) -> .unwrap_or)       |
|  v74     | 5e67e41acb | cargo-audit pin bump ^0.21 -> ^0.23 (CVSS 4.0 strings)        |
|  v82     | 1f0cab2bdb | per-PR Criterion bench regression check (CI workflow step)   |
|  v83     | 00b5dd796c | bench baseline = max(local, CI); status-tracking list fix     |

## Bug fixes recorded

- **v3 (3 fixes)**: BSGS m = ceil(sqrt(r)), qr_sqrt TS shift clamp,
  `build_factor_base` mirroring Python's try-both-signs logic.
- **v22**: cube_root_envelope parity — Rust used `(p as f64).powf(1.0/3.0) as u64`
  (floor cast); Python uses `int(round(p ** (1.0/3)))` (banker's rounding).
  New `cube_root_envelope(p) -> u64` library function matches Python
  byte-exactly.  Spotted at `p=19`.
- **v23**: shadowing bug — `let (b, v_at_b_min) = minimal_b(...)` shadowed
  the curve parameter `b` (line 121 of `src/main.rs::run_once`),
  causing JSON's `B` and `B_min_for_|V|>=8` fields to write the
  chosen B_min instead of those two fields' distinct meanings.  Fix:
  rename to `b_min`.  Spotted by extending `cmp_python.py`'s
  byte-field check.

## Honest negatives recorded

- **v6 attempted single-BSGS via `dlog(-P) = r - dlog(P)`** —
  regressed `1.47.l` from `verified_eq` to `MISMATCH` because the
  recoverer's matrix convention assumed V's sign consistency.
  Reverted.  `HONEST_V6.md` captures the diagnostic.

## Test counts over time

| Artifact | lib tests | bin tests | tests/ ext | total |
|---------:|----------:|----------:|-----------:|------:|
|  v17     | 11        | 0         |  0         | 12    |
|  v25     | 14        | 8         |  0         | 22    |
|  v42     | 14        | 8         |  9         | 31    |
|  v60     | 14        | 8         | 36         | 58    |
|  v83     | 14        | 8         | 36         | 58    | (perf regression check added; tests unchanged) |

## Clippy status

| Artifact | clippy -- -D warnings |
|---------:|:-----------------------|
|  v25     | 21 warnings             |
|  v26     | clean                   |

## Cross-toolchain portability (post-v35)

Following the v35 cross-toolchain portability fix, the lane passes
all 8 runbook gates under both:

- Homebrew rustc 1.93.1 (Apple silicon)
- rustup-stable rustc 1.100.0

## Runbook gates over time

| Artifact | gates in runbook's rust_runner step                    |
|---------:|:--------------------------------------------------------|
|  v27     | 4 (build, test, clippy, run_toy_catalog)                |
|  v32     | 5 (+ cargo fmt --check)                                 |
|  v36     | 6 (+ cargo bench --no-run, cargo doc)                   |
|  v37     | 7 (+ cargo audit --no-fetch)                            |
|  v38     | 8 (no change in the runbook; CI-side GH Actions added)  |

## Criterion bench timings (post-v36)

Recorded on an Apple-silicon box, rustc 1.93.1, `opt-level = 3`,
sample size 100 with 3 s warm-up:

| Bench                         | Time / iter        |
|-------------------------------|--------------------|
| `bsgs_log_F19`                | ~      2 ns        |
| `cube_root_envelope_F47`      | ~      5 ns        |
| `qr_sqrt_F47`                 | ~     28 ns        |
| `add_F19`                     | ~     53 ns        |
| `cbrt_u64_u64MAX`             | ~     64 ns        |
| `qr_sqrt_F53`                 | ~     73 ns        |
| `scalar_F19`                  | ~    257 ns        |
| `build_factor_base_F53`       | ~ 11,733 ns (~ 12 us) |

## Notes for archaeologists

- `cargo test --release` runs 14 lib + 8 bin + 0 doc-tests, plus 9
  tests-exclusive (`tests/external_consume.rs`) = 31 total (post-v42).
- `cargo clippy --release --no-deps --all-targets -- -D warnings` is
  clean (post-v26).
- The lane's tech-bridge to the python catalog is
  `cmp_python.py` (in `src/`), which compares JSON outputs and reports
  `n_match_byte_fields 7/7` along with `n_match_verdict 7/7` and
  `n_match_decoded 7/7`.
- See `STATUS.md` for the post-v38 status snapshot.
- See `README.md` for the build/run commands.
- See `READER_NOTES.md` for the bug-hunt story.
- See `HONEST_V6.md` and `V23_FIX_NOTES.md` for archived negatives.
- See `LANG_CMP.md` for the cross-language comparison transcript.
- See `v5_RUST_SHORT_CIRCUIT.md` for the v5 op-count justification.
- See `BENCHMARKS.md` for the post-v36 Criterion bench discography.
- The m=6 lane runbook (`research/cuberoot_fp_m6_20261206/
  src/run_runbook.py`) runs the 8 sequential gates inside its
  `rust_runner` step.
- The lane's CI workflow (`.github/workflows/m6-lane-8-gate-runbook.yml`)
  re-runs the same gate stack on every lane-touching PR.
