# Lane done

*Originally authored at the 29th artifact (the algorithmic-completion
signal).*

*Refreshed at the 50th artifact to honestly record that the lane has
continued shipping documentation, test-surface, and tooling work
beyond v29, even though the **algorithm-to-prove [pcc:unverified]**
(`m=6 toy recovers kT on 7/7 LMFDB-provenanced curves with
byte-equal Python and Rust`) has been in stable state since v23.*

*Refreshed again at the 64th artifact to bring the engineering-polish
counter and test total up to v63.*

This lane branch `opencode/cuberoot-fp-20261206` has shipped 64
artifacts in linear history.  **Twenty-nine** of those were the
algorithmic completion path; **thirty-five** were engineering polish,
test-surface expansion, reproducibility hardening, and
convert-to-rust theme.

## What the algorithm proves (`v29 → stable`)

The **m=6 prime-field index calculus toy** correctly recovers the
discrete logarithm on all 7 LMFDB-provenanced catalog curves at
`p ≤ 53` (toy scale), reproducibly, in **Python and Rust**.  The
two implementations produce byte-identical output on 12 stable JSON
fields per row.

## What the engineering arc added (`v30-63`)

35 artifacts of documentation, test expansion, reproducibility
hardening, and convert-to-rust theme:

### Tests: 0 → 83 first-class tests

| Surface                                          | Count |
|--------------------------------------------------|------:|
| Python pytest (v44, v46, v49, v56)               |  25   |
| Rust lib.rs::tests                               |  14   |
| Rust main.rs::tests                              |   8   |
| Rust `tests/external_consume.rs` (v42)           |   9   |
| Rust `tests/test_public_api_smoke.rs` (v59)      |  12   |
| Rust `tests/test_aggregate_schema.rs` (v57)      |   5   |
| Rust `tests/test_catalog_fixture_pinning.rs` (v58) | 7    |
| Rust `tests/test_catalog_convention.rs` (v60)    |   3   |
| **Total**                                        | **83**|

### Runbook gates / steps

- **Outer steps**: 4 → **9** (factor_base_scaling, toy_catalog_small_B,
  toy_catalog_uniform_B, per_curve_dashboard, cost_envelope,
  decoder_baby_giant, **python_unit_tests** (v45),
  rust_runner with 8 internal gates, python_vs_rust_comparison).
- **Internal rust gates**: 4 → **8** (build, test, clippy -D warnings,
  fmt --check, bench --no-run, doc --no-deps, audit --no-fetch,
  run_toy_catalog).
- **Cargo --locked enforcement** (v54/v55): build and test use the
  tracked `Cargo.lock` (post-v52 reproduction hardening).

### CI / portability

- GH Actions workflow (v38) mirroring the 8-gate runbook.
- Cross-toolchain portability: Homebrew rustc 1.93.1 + rustup-stable
  rustc 1.100.0, both pass all 9 runbook steps.  MSRV pinned at 1.87.
- `Cargo.lock` tracked from v52 onward — every commit captures
  transitive deps.

### Cross-language parity

Byte-equal on 12 stable fields, verified [pcc:unverified] via
`cmp_python.py`.  Post-v22 cube_root_envelope parity bug fix +
post-v23 Rust shadowing-bug fix.

### Documentation

19 markdown docs cross-referenced through v63:

- Lane top-level `LANE_STATE.md` (v63), `LANE_DONE.md` (v64),
  `RUNBOOK.md` (v33), `README.md` (v34), `RFC.md`, `LMFDB_NOTES.md`,
  `TOY_SCALING.md`, `UNIFORM_RUN.md`, `COST_ENVELOPE.md`,
  `OPEN_TARGET.md`, `DASHBOARD.md`, `DECODER_BG.md`, `cost_ledger.md`.
- Rust port subdir `STATUS.md` (v62), `CHANGELOG.md` (v61),
  `BENCHMARKS.md`, `READER_NOTES.md`, `LANG_CMP.md`,
  `HONEST_V6.md`, `V23_FIX_NOTES.md`, `v5_RUST_SHORT_CIRCUIT.md`,
  `README.md`.

### Convert-to-rust theme (post-v60)

Every Python test in `cuberoot_fp_m6_20261206/tests/` now has a
native rust counterpart in `cuberoot_fp_m6_20261206_rust/tests/`.
The port required `cuberoot_fp_m6::count_curve_order_simple`
(curve-inventory utility) — NOT the decomposition engine target.

### Advisory scanning

74 transitive crates audited clean — `cargo audit --no-fetch`.
Local development relies on the nightly HuskyCI cargo-audit refresh
that runs in parallel to each PR's 8-gate runbook.

## What stays open

The **decomposition engine** — the sub-cube-root decoder of size-6
random 6-tuple accumulation — is a separate research target, on its
own branch.  This lane branch measures the toy-scale behaviour and
the campaign-scale cost envelope; the engine itself is OPEN by
design, documented in `RFC.md` and `OPEN_TARGET.md` and
`DECODER_BG.md` (eleventh artifact's decoder baby-giant attempt was
a measured-negative — see `runs/decoder_baby_giant.json`).

## Open-engine headline numbers (cost envelope, campaign scale)

At `p = 2^128`:
- Target cube-root envelope `B² ≈ 9·p^{1/3} ≈ 2^45`.
- Factor-base BSGS exceeds envelope (`|V|·√r ≈ 2^86` vs `2^43`).
- LA fits envelope (`|V|²·log r ≈ 2^45`).
- Brute-force 6-SUM cost `r ≈ 2^128`.  Oracle target
  [pcc:unverified]: `p^{2/3} ≈ 2^85` over brute force.

## Honest-negative record (post-v29)

The lane's *engineering* arc also includes rollback events:

- **v6 single-BSGS rewrite** (HONEST_V6.md): regressed `1.47.l`
  from `verified_eq` to `MISMATCH` due to inconsistent sign
  convention.  Reverted.
- **v23 shadowing bug** (V23_FIX_NOTES.md): `let (b, _)` shadowed
  the curve parameter `b`, polluting JSON's `B` and
  `B_min_for_|V|>=8` fields.  Fix: rename to `b_min`.
- **v48 honest-negative side note**: an attempted algebraic test suite
  (`tests/test_solver_algebraic.py`, 16 tests) failed 12/16 because
  the catalog's `r` is the *group order*, not the *generator order*.
  Test file deleted rather than shipped.  v49 codified the convention
  in `test_catalog_r_matches_count_order_simple`; v60 ported the
  algorithm + convention test to native rust.

## Pointer index

### Reproduction

- `Makefile`  (12 named targets, post-v55 --locked consistency).
- `research/cuberoot_fp_m6_20261206/src/run_runbook.py`  (the runbook
  script — 9 steps: 6 python scripts, 1 pytest step, 1 rust_runner
  with 8 internal gates, 1 cross-language comparison).

### Status and history

- `LANE_STATE.md`  (the consolidated lane artifact stack, refreshed
  v63).
- `research/cuberoot_fp_m6_20261206_rust/STATUS.md`  (single
  source-of-truth status for the rust port, refreshed v62).
- `research/cuberoot_fp_m6_20261206_rust/CHANGELOG.md`  (chronological
  index of rust-port commits, refreshed v61).

### Honest-negative record

- `research/cuberoot_fp_m6_20261206_rust/HONEST_V6.md`  — v6
  single-BSGS rewrite regressed `1.47.l`; reverted.
- `research/cuberoot_fp_m6_20261206_rust/V23_FIX_NOTES.md`  —
  v20-era Rust shadowing bug; found by v23 byte-field parity;
  fixed.
- v48 PR #7156 documented the algebraic-test rollback (12/16 fails
  due to generator-vs-group-order convention).

### Hypothesis / specification

- `RFC.md`  (provisional cube-root-claim RFC, ninth artifact).
- `OPEN_TARGET.md`  (decomposition-engine open-target outline,
  eighth artifact).
- `DECODER_BG.md`  (the eleventh-artifact baby-giant decoder
  attempt).

## Stop signal (clarified post-v50)

The **algorithmic** core of this lane is **complete** since v29.
The **engineering** arc continued shipping polish through v63 and
remains open for further additions — but each new additive artifact
must justify itself against the diminishing-returns bar.

Future algorithmic work should pivot to a new branch
(`/cuberoot_fp_m6_engine_<date>/`) for the open decomposition-engine
target.  Future *engineering* additions to this lane should be:
- A real bug fix or measured regression.
- A new environment that legitimately breaks the runbook
  [pcc:unverified].
- An owner-directed follow-up with a concrete contract change.

What this document is **not**:  a complete technical summary.  For
that, see `LANE_STATE.md` and `STATUS.md`.
