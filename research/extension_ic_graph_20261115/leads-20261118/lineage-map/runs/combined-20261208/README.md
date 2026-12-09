# Combined composition run (C1+C2+C3) — 2026-12-08 (governing verdict of record)

**The combined round's complete record** for cube-root goal 3
(`../../PROTOCOL.md` §4: the combined arm carries all passing flags; the
combined verdict governs). Harness: OpenCode, model qwen4. No pcc claim is
registered; every number `[pcc:unverified]`; nothing here is a validated
row, a leaderboard row, or a ranking against rho. The full narrative is
`REPORT.md` (and `REPORT.pdf` with all three figures).

## Governing verdict of record

- **R_relations (X/B) = 0.918377, 95% CI [0.917555, 0.919204] → REDUCES**
  (frozen rule; the C1+C3 relations effect, composed: the point estimate
  equals 0.932477 × 0.984879 — the C1 and C3 verdicts — to six decimals,
  the composition consistency of the two independent relations effects).
- **R_linear_algebra (X/B) = 0.436414, 95% CI [0.434776, 0.438091] →
  MATERIAL-REDUCTION** (frozen rule U < 0.8; the C2 effect — the point
  estimate equals the C2 verdict's exactly; C1/C3 do not touch the LA
  phase).
- R_descent 1.000000 exactly (built-in control); R_front 0.874970;
  R_pipeline 0.943207; E2E_with_l1c1_descent 0.912887 [0.910426, 0.915380]
  (the frozen C1 convention: front + C_l1c1).
- Cohort sums (bitops): relations B 133,658,553,247,814 → X
  122,749,003,062,020 (delta −10,909,550,185,794); LA B 13,270,131,674,794
  → X 5,791,271,386,650 (delta −7,478,860,288,144); descent identical
  (176,705,474,639,372). The X relations sum equals the C3 record's W-arm
  sum exactly; the X LA sum equals the C2 record's W-arm sum exactly.
- W8 certified 128/128 targets, 0 fallbacks, small8 share minimum 1.0.
- Classification: **engineering** — the counted cost of the named baseline
  falls at the measured scope in both primaries; the ratios to the floor
  are flat (the three cuts are known mechanisms ported from arm A / the
  lane's own sieve). No advance claim; no distance-to-rho recomputation
  (§5a gaps open; no ranking).

## The run

- Arms: B (control: the frozen bit-identical `arm_bc_prepare` binary —
  the pre-cut baseline recipe, F-acc only; REPRODUCE against the frozen
  C1 record's B rows on every target) vs X (candidate:
  `arm_combined_prepare` with **STICK=1 + W8=1 + SHAREDBFAST=1** — the
  combined recipe; `xflags.txt` records the flags at startup).
- 128 frozen targets, rotating order, one process at a time, non-isolated
  host (counted bitops are the metric; CPU ratio 0.9771 indicative only).
- History: attempt 1 (the first complete run) carried STICK+W8 only — the
  runner's xflags conditional had a missing `import json`; it is preserved
  as the labeled C1+C2 composition measurement
  (`../combined-20261208-attempt1/`), the check is fixed (a grep on the
  build record), and this run (attempt 2) is the protocol's combined arm.
  The first attempt's earlier resume history (the t0031 malformed-TIMEFORMAT
  failure, the t0089 class) is preserved at
  `../combined-20261208-failed/`.
- Gates per target: REPRODUCE (B == the frozen C1 B rows), IDENTITY (X's
  dexact + quotient byte-identical to B's), NONCOST, RANK-amended
  (AMENDMENT_2 A2: certified rank + kernel identity + scalar identity),
  W8-STRUCTURE (≤8 share ≥ 0.99), W8-CERT (independent orthogonality
  recount), descent control. All pass on all 128 (controls.kv).

## Files

- `results.tsv` — 128 rows × 17 columns (header documented in
  `../../exec_analyze_combined.rs`); `analysis.json` (bootstrap seed
  20261231, 20,000 resamples, paired cluster); `controls.kv`; `OUT.sha256`;
  `xflags.txt` (`X flags: STICK=1 W8=1 SHAREDBFAST=1`);
  `build_record.json` (the candidate build: chainB + patch_w8.py +
  patch_sharedbfast.py; the control is the frozen `arm_bc_prepare`
  `5d24a54d…`).
- `RAW_MANIFEST_cb-run3.sha256` — the 768 per-target raw files
  (`/home/adamburan/work/scratch-cuberoot/cb-run3/out/`, local-only
  custody, no S3 on this host — the standing precedent).
- `fig1_per_target_relations.svg/.png` — per-target relations ratio
  (128 bars) with the ratio-of-sums line and CI band.
- `fig2_per_target_la.svg/.png` — per-target LA ratio, same treatment.
- `fig3_cohort_phases.svg/.png` — cohort relations + LA sums B vs X with
  the deltas and the E2E panel.
- `REPORT.pdf` — this record's text pages + all three figures.

## Provenance of the record itself

- Inputs: the hash-verified reconstructed S1 tree (128/128 raw sha256
  matches); seeds from the lane's frozen nonce via `fresh-scaling-gen`.
- Candidate build: `../../build/build_combined.sh` (the frozen chainB tree
  with the matching `jv_sieve.rs` hash + patch_w8.py +
  patch_sharedbfast.py; all hashes in `build_record.json`); the frozen
  l1c1-cost lane source is unmodified (its SOURCES.sha256 keeps
  verifying).
- Run: `../../run_combined.sh` (attempt 2; the fixed xflags check),
  analyzer `../../exec_analyze_combined.rs`.
- Dev-target pre-check (t0000, flags typed explicitly) preceded the run:
  dexact + quotient identical; relations ratio 0.919923, LA ratio 0.430656
  (`[pcc:unverified]`; the session log carries the entry).