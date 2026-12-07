# Frozen composition run — verdict of record (2026-12-07)

Descriptive record; it sits beside the run's records and does not promote any
hypothesis. Harness: OpenCode, model qwen4. No PCC claim is registered; every
number is `[pcc:unverified]`; nothing here is a validated row or a ranking
against rho.

## Question

Does cut C1 — the no-line-only Stickelberger parity screen (path A's R4/R10
mechanism, ported to path B's `factor_lazy_quads` at the column-computing
placement, minus the g2 machinery that the quadtab invariant makes redundant)
— reduce the relation phase of the current champion pipeline
(relroots→qsplit chain + nagao-nof4 L1+C1 descent), counted in bitop/v1,
without changing any output byte? (cube-root goal 3,
`lineage-map/PROTOCOL.md` + `AMENDMENT_1.md`, frozen before any measured
data; pre-data prediction R_relations ≈ 0.93–0.98.)

## Method

- 128 fresh p1009 targets of l1c1-cost run 1, reconstructed from the
  committed records (`reconstruct_s1.sh`; 128/128 matched against
  `targets.tsv` and `RAW.sha256.part*`), collect seeds from the committed
  nonce via the pinned generator.
- Three arms per target, rotating order: **A** = frozen chain binary (the
  PC1 reproduction subject), **B** = chain + F-acc + STICK patch without
  STICK env (the PC0 subject), **C** = B with `STICK=1` (the synthesis arm).
- Gates per target: PC1 (A's counted phase costs reproduce the committed
  qsplit arm-B row), PC0 (B outputs byte-identical to A), IDENTITY (C outputs
  byte-identical to B), RANK (C rank_checks equal B's, wall-stripped).
- The first frozen-run attempt (OUT `frozen-out`) died at t0089's extraction
  on a one-off malformed TIMEFORMAT field; the failure is preserved at
  `../frozen-20261207-failed/` and the resume runner (`run_resume.sh`,
  l1c1-cost resume precedent) inherited the 89 gated rows and re-ran
  t0089..t0127 with all gates plus strict `.time` validation. This record is
  the resume run's output (OUT `frozen-out2`).

## Verdict of record (analysis.json, bootstrap seed 20261217)

| endpoint | point | 95% CI | rule |
|---|---:|---|---|
| **R_relations (C/B)** | **0.932477** | [0.931611, 0.933384] | **REDUCES** (U < 1.0; not below 0.8) |
| R_front (C/B) | 0.938635 | — | secondary |
| R_pipeline (C/B) | 0.972126 | [0.970113, 0.973967] | secondary |
| E2E_with_l1c1_descent (C/B) | 0.957245 | [0.955846, 0.958681] | secondary (descent = run-1 C_l1c1) |
| R_linear_algebra (C/B) | 1.000000 | — | expected exactly 1 ✓ |

- Cohort relations sums: A 128,942,854,911,824; B 133,658,553,247,814;
  C 124,633,539,358,842 bitops.
- **F-acc (accounting class, no gain claimed):** +4,715,698,335,990 — the
  incidence charge the frozen callers dropped (relations B − A), now counted
  in every arm.
- **C1 effect:** −9,025,013,888,972 relations bitops (C − B).
- CPU indicative (non-isolated): C/B 0.9711.
- The verdict sits inside the frozen pre-data prediction band (0.93–0.98) at
  its lower edge; the dev-target measurements (t0000 0.934, t0001 0.940,
  AMENDMENT_1 A6) were made before the run and are remeasured by it.

## Classification

**Engineering** under AGENTS.md §3: the counted cost of the named baseline
(arm B, the current champion configuration with the F-acc correction) falls
at the measured scope (relations phase, 128 frozen targets), with every
answer verified (byte-identical outputs, rank checks equal, scalar recovery
unchanged) and the protocol frozen before timing. The ratio to any floor is
unchanged (no advance claim); no distance-to-rho figure is recomputed here
(the §5a null-count gaps stay open, so the distance remains a lower bound
elsewhere in the lane and no ranking is permitted).

## A/A determinism

`aa_check.py` on the resume run's results.tsv vs the mechanism-verification
(smoke) run's: **IDENTICAL COUNTS on 128 rows, 16 columns each**. On this
host the rebuilt binaries are bit-identical across the two runs
(arm_a_prepare sha256 `2c1c2bea…`, arm_bc_prepare sha256 `5d24a54d…` in both
build records) — the cross-host hash caveat (lacscale precedent) applies to
other hosts, not here.

## Provenance

- Host: AMD Ryzen Threadripper PRO 9975WX (32c/64t), one process at a time,
  no isolation (wall/cpu indicative only), local, no paid compute, no network.
- Toolchain: rustc 1.98.0 (88d9e12ae 2026-08-18), `--offline --locked`.
- Binaries: arm_a_prepare `2c1c2bea8a4a3b288f17adc3b50a6631319e153ee5a81e497997ff040e6b4487`,
  arm_bc_prepare `5d24a54d6969e4cae431726bc4f4f9430bb77192fd270f09b9fec61474dd9897`.
- Patched sources: chainA jv_sieve.rs `7c24046f…`, chainB jv_sieve.rs
  `88d01452…`; patches: patch_facc.py `c4bee580…`, patch_stick.py `5c45646f…`
  (full record: build_record.json, committed with this report).
- Inputs: nonce `9819c501…a791`; per-target public files verified against
  `RAW.sha256.part*` at reconstruction; PC1 re-verified the committed qsplit
  row on every target of both runs.
- Raw trees (local-only custody, the goal-4 S3 blocker): inherited rows from
  `frozen-out` (89 targets; manifest in `../frozen-20261207-failed/`), rerun
  rows from `frozen-out2` (39 targets; manifest committed with this report).

## What this does not establish

- No pcc claim; no validated row; no leaderboard/benchmark row (the
  validation gate's replay certificate, validator report and matched rho
  reference are not part of this round).
- No distance-to-rho recomputation and no ranking against rho.
- C2 (W8 LA) and C3 (SharedBFast premult) are unmeasured; C3 needs its own
  primary arm per the frozen matrix before any combined run.
- The screen's soundness evidence is the identity gates on 128 targets
  (~10^7 screened-eligible B-planes in aggregate) plus the mathematical
  case-checks in patch_stick.py's docstring; it is not a proof obligation
  discharged here.
