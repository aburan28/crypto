# Lane done

*Originally authored at the 29th artifact (the algorithmic-completion
signal).*

*Refreshed at the 50th artifact to honestly record that the lane has
continued shipping documentation, test-surface, and tooling work
beyond v29, even though the **algorithm-to-prove [pcc:unverified]**
(`m=6 toy recovers kT on 7/7 LMFDB-provenanced curves with
byte-equal Python and Rust`) has been in stable state since v23.*

This lane branch `opencode/cuberoot-fp-20261206` has shipped 50
artifacts in linear history.  **Twenty-nine** of those were the
algorithmic completion path; **twenty-one** were engineering polish,
test-surface expansion, and reproducibility hardening.

## What the algorithm proves (`v29 → stable`)

The **m=6 prime-field index calculus toy** correctly recovers the
discrete logarithm on all 7 LMFDB-provenanced catalog curves at
`p ≤ 53` (toy scale), reproducibly, in **Python and Rust**.  The
two implementations produce byte-identical output on 12 stable JSON
fields per row.

## What the engineering arc added (`v30-50`)

21 artifacts of documentation, test expansion, and reproducibility
hardening:

- **Tests**: 0 → 51 first-class tests
   - Python pytest: 20 (`test_catalog_convention` 2, `test_catalog_fixture` 7,
     `test_python_core` 11) [pcc:unverified column convention].
   - Rust unit: 31 (`lib.rs::tests` 14, `main.rs::tests` 8,
     `tests/external_consume.rs` 9).
- **Runbook gates**: 4 → 8 (build, test, clippy, fmt, bench-no-run,
  doc, audit, run_toy_catalog).
- **CI**: GH Actions workflow mirroring the 8-gate runbook.
- **CLI**: `Makefile` with 10 named targets for downstream
  consumers.
- **Cross-toolchain portability**: Homebrew rustc 1.93.1 + rustup-stable
  rustc 1.100.0, both pass all 8 runbook gates.  MSRV pinned at 1.87.
- **Cross-language parity**: byte-equal on 12 stable fields, verified
  [pcc:unverified] via `cmp_python.py`.
- **Documentation**: 14 markdown docs cross-referenced through v50.
- **Advisory scanning**: 74 transitive crates audited clean.

## What stays open

The **decomposition engine** — the sub-cube-root decoder of size-6
random 6-tuple accumulation — is a separate research target, on its
own branch.  This lane branch measures the toy-scale behaviour and
the campaign-scale cost envelope; the engine itself is OPEN by
design, documented in `RFC.md` and `OPEN_TARGET.md` and
`DECODER_BG.md` (eleventh artifact's decoder baby-giant attempt was
a measured-negative — see `runs/decoder_baby_giant.json`).

## Honest-negative record (post-v29)

The lane's *engineering* arc also includes rollback events:

- **v48 honest-negative side note**: an attempted algebraic test suite
  (`tests/test_solver_algebraic.py`, 16 tests) failed 12/16 because
  the catalog's `r` is the *group order*, not the *generator order*.
  Test file deleted rather than shipped.  v49 codified the convention
  in `test_catalog_r_matches_count_order_simple`.

## Pointer index

### Reproduction

- `Makefile`  (10 named targets: `make help` enumerates them,
  `make all` runs the entire pipeline).
- `research/cuberoot_fp_m6_20261206/src/run_runbook.py`  (the runbook
  script — 9 steps: 6 python scripts, 1 pytest step, 1 rust_runner
  with 8 internal gates, 1 cross-language comparison).

### Status and history

- `LANE_STATE.md`  (the consolidated lane artifact stack).
- `research/cuberoot_fp_m6_20261206_rust/STATUS.md`  (single
  source-of-truth status for the rust port, refreshed post-v38).
- `research/cuberoot_fp_m6_20261206_rust/CHANGELOG.md`  (chronological
  index of rust-port commits, refreshed through v43).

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
The **engineering** arc continued shipping polish through v50 and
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
