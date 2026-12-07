# CHANGELOG — Rust port m=6

Thirty-first m=6-lane artifact.  Chronological changelog of the
Rust port subdirectory's commits since `opencode/cuberoot-fp-20261206`
was established in December 2026.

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
|  v31     | this      | this changelog                                               |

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

| Artifact | lib tests | bin tests | doc-tests | total |
|---------:|----------:|----------:|----------:|------:|
|  v17     | 11        | 0         | 1         | 12    |
|  v25     | 14        | 8         | 1         | 23    |

## Clippy status

| Artifact | clippy -- -D warnings |
|---------:|:-----------------------|
|  v25     | 21 warnings             |
|  v26     | clean                   |

## Notes for archaeologists

- `cargo test --release` runs 14 lib + 8 bin + 1 doc-test (post-v25).
- `cargo clippy --release --no-deps --all-targets -- -D warnings` is
  clean (post-v26).
- The lane's tech-bridge to the python catalog is
  `cmp_python.py` (in `src/`), which compares JSON outputs and reports
  `n_match_byte_fields 7/7` along with `n_match_verdict 7/7` and
  `n_match_decoded 7/7`.
- See `STATUS.md` for the post-v27 status snapshot.
- See `README.md` for the build/run commands.
- See `READER_NOTES.md` for the bug-hunt story.
- See `HONEST_V6.md` and `V23_FIX_NOTES.md` for archived negatives.
- See `LANG_CMP.md` for the cross-language comparison transcript.
- See `v5_RUST_SHORT_CIRCUIT.md` for the v5 op-count justification.
