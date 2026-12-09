# C3 (SharedBFast) composition run — 2026-12-08 (verdict of record)

**The run's complete record** for cube-root goal 3's C3 cut — A's
SharedBFast base-restricted rho pre-multiplication hoisted from the
per-line sieve loop to the per-B build (`../../PROTOCOL.md` H3 +
`../../AMENDMENT_2_C2_W8.md`'s round pattern; the cut runs batched with C1
per H3). Harness: OpenCode, model qwen4. No pcc claim is registered; every
number `[pcc:unverified]`; nothing here is a validated row, a leaderboard
row, or a ranking against rho. The full narrative is `REPORT.md` (and
`REPORT.pdf` with both figures).

## Verdict of record

- **R_relations (W/K) = 0.984879, 95% CI [0.984812, 0.984947] → REDUCES**
  (frozen rule: U < 1.0). The protocol's pre-data prediction was
  0.99–1.00 ("expected magnitude small"); the measured ratio sits below
  the predicted band — the prediction is frozen pre-data, the deviation is
  recorded here, and the verdict comes from the rule, not the prediction.
- R_linear_algebra 1.000000 exactly; R_descent 1.000000 exactly — the
  built-in controls (C3 touches neither phase).
- R_front 0.986349; R_pipeline 0.994013;
  E2E_with_l1c1_descent 0.990673 [0.990394, 0.990951] (the frozen C1
  convention: front + C_l1c1).
- Cohort relations sums: K (control) 124,633,539,358,842; W (candidate)
  122,749,003,062,020 bitops; delta −1,884,536,296,822. The control's
  cohort sum equals the frozen C1 record's C-arm sum exactly — the control
  arm is that record's own bit-identical binary.
- IDENTITY: dexact + quotient byte-identical on all 128 targets — the
  mechanism is a pure computation optimization, as designed.
- Classification: **engineering** — the counted cost of the named baseline
  falls at the measured scope; the ratio to the floor is flat (a known
  hoist optimization ported from arm A). No advance claim; no
  distance-to-rho recomputation (§5a gaps open; no ranking).

## Files

- `results.tsv` — 128 rows × 15 columns (header documented in
  `../../exec_analyze_c3.rs`); K = control (the frozen bit-identical
  `arm_bc_prepare` binary, C recipe), W = candidate (`arm_c3_prepare`,
  C recipe + SHAREDBFAST=1, batched with C1 per H3).
- `analysis.json` — the verdict (bootstrap seed 20261229, 20,000 resamples,
  paired cluster over targets; xorshift64*).
- `controls.kv` — the per-target gates: reproduce, identity, noncost, rank,
  la_identity, descent_identity all pass.
- `OUT.sha256` — results.tsv + analysis.json.
- `build_record.json` — the candidate build (toolchain, pre-patch driver +
  jv_sieve hashes, patched-source hashes, the patch hash, the binary
  hash); the control binary is the frozen `arm_bc_prepare` (`5d24a54d…`,
  hash-checked at run start against the committed
  `../frozen-20261207/build_record.json`).
- `RAW_MANIFEST_c3-out.sha256` — the 768 per-target raw files
  (`/home/adamburan/work/scratch-cuberoot/c3-run/out/`, local-only custody,
  no S3 on this host — the C1/C2 precedent).
- `fig1_per_target.svg/.png` — per-target relations ratio (128 bars) with
  the ratio-of-sums line and the CI band (dynamic Y range).
- `fig2_cohort_phases.svg/.png` — cohort relations sums K vs W with the
  delta and the E2E panel (the frozen C1 convention).
- `REPORT.pdf` — this record's text pages + both figures.

## Provenance of the record itself

- Inputs: the hash-verified reconstructed S1 tree
  (`/home/adamburan/work/scratch-cuberoot/s1`, 128/128 raw sha256 matches);
  seeds from the lane's frozen nonce via `fresh-scaling-gen` (role
  l1c1-collect).
- Control arm: the frozen C1 record's binary, bit-identical on this host;
  every target's counted values reproduce the frozen C rows exactly (the
  REPRODUCE gate, all 128), and the cohort relations sum equals the frozen
  record's C-arm sum exactly.
- Candidate arm: `../../build/build_c3.sh` from the integrity-verified
  frozen chainB tree + `../../build/patch_sharedbfast.py` (hash in
  `build_record.json`); the frozen l1c1-cost lane source is unmodified.
- Run: `../../run_c3.sh`, rotating arm order, one process at a time,
  non-isolated host (counted bitops are the metric; the CPU panel is
  indicative only — ratio 0.9902).
- Dev-target pre-check (t0000) preceded the run: dexact + quotient
  identical, relations ratio 0.984873, LA + descent identical
  (`[pcc:unverified]`; the session log carries the entry).