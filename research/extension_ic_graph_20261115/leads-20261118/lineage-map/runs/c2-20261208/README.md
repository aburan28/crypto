# C2 (W8) composition run — 2026-12-08 (verdict of record)

**The run's complete record** for cube-root goal 3's C2 cut — A's AddChain
scalar Wiedemann tracker in the LA phase (`../../PROTOCOL.md` H2 +
`../../AMENDMENT_2_C2_W8.md`, frozen pre-data). Harness: OpenCode, model
qwen4. No pcc claim is registered; every number `[pcc:unverified]`; nothing
here is a validated row, a leaderboard row, or a ranking against rho. The
full narrative is `REPORT.md` (and `REPORT.pdf` with both figures).

## Verdict of record

- **R_linear_algebra (W/K) = 0.436414, 95% CI [0.434786, 0.438092] →
  MATERIAL-REDUCTION** (frozen rule: U < 0.8; inside the protocol's
  pre-data prediction band [0.3, 1.0]).
- R_relations 1.000000 exactly — the built-in control (the relations sums
  are equal on every target; the cohort sum 124,633,539,358,842 equals the
  frozen C1 record's C-arm sum exactly).
- R_front 0.945824; R_pipeline 0.976239;
  E2E_with_l1c1_descent 0.962987 [0.961483, 0.964452] (corrected
  2026-12-08 — see the correction note below).
- Correction (accounting class, no algorithm change): the first analysis
  computed this secondary field as front + descent + LA + C_l1c1, which
  double-counted the LA phase (front already contains it) and added
  descent on top of the C_l1c1 substitution; the frozen C1 convention
  (PROTOCOL.md §4) is front + C_l1c1. The corrected field is
  0.962987 [0.961483, 0.964452] (was 0.961846 [0.959055, 0.964425]).
  The primary R_linear_algebra and every gate are unaffected; the
  results.tsv data is unchanged and the field is recomputed
  deterministically from it (same bootstrap seed).
- Cohort LA sums: K (control) 13,270,131,674,794; W (candidate)
  5,791,271,386,650 bitops; delta −7,478,860,288,144.
- W8 certified 128/128 targets, 0 fallbacks; the W8-STRUCTURE gate's
  ≤8 share is 1.0 on every target (min = mean = 1.0; the AddChain fast
  path covers every entry on this lane's matrices).
- Classification: **engineering** — the counted cost of the named baseline
  falls at the measured scope (MATERIAL-REDUCTION is the frozen decision
  rule's verdict; the AGENTS.md §3 class is engineering: a known algorithm
  class, W8, ported from arm A; the ratio to the floor is flat). No advance
  claim; no distance-to-rho recomputation (§5a gaps open; no ranking).

## Files

- `results.tsv` — 128 rows × 17 columns (header documented in
  `../../exec_analyze_c2.rs`); K = control (the frozen bit-identical
  `arm_bc_prepare` binary, C recipe), W = candidate (`arm_c2w8_prepare`,
  C recipe + W8=1).
- `analysis.json` — the verdict (bootstrap seed 20261223, 20,000 resamples,
  paired cluster over targets; xorshift64*).
- `controls.kv` — the per-target gates: reproduce, identity, noncost,
  rank_amended, w8_structure, w8_cert, relations_identity all pass;
  w8_fallbacks 0; w8_min_small8_share 1.0.
- `OUT.sha256` — results.tsv + analysis.json.
- `build_record.json` — the candidate build (toolchain, pre-patch driver
  hash, patched-source hashes incl. the byte-for-byte markowitz copy, the
  patch hash, the binary hash); the control binary is the frozen
  `arm_bc_prepare` (`5d24a54d…`, hash-checked at run start against the
  committed `../frozen-20261207/build_record.json`).
- `RAW_MANIFEST_c2-out.sha256` — the 773-file raw tree
  (`/home/adamburan/work/scratch-cuberoot/c2-run/out/`, local-only custody,
  no S3 on this host — the C1 precedent): per-target dexact.jsonl.gz,
  pipeline.summary.json, quotient.json for both arms, the runner log and
  the .time files.
- `fig1_per_target.svg/.png` — per-target LA ratio la_W/la_K (128 bars)
  with the ratio-of-sums line and the CI band.
- `fig2_cohort_phases.svg/.png` — cohort LA sums K vs W with the delta and
  the E2E_with_l1c1 panel.
- `REPORT.pdf` — this record's text pages + both figures.

## Provenance of the record itself

- Inputs: the hash-verified reconstructed S1 tree
  (`/home/adamburan/work/scratch-cuberoot/s1`, 128/128 raw sha256 matches;
  `reconstruct_s1.sh`); seeds from the lane's frozen nonce via
  `fresh-scaling-gen` (role l1c1-collect).
- Control arm: the frozen C1 record's binary, bit-identical on this host;
  every target's counted values reproduce the frozen C rows exactly
  (the REPRODUCE gate, all 128).
- Candidate arm: `../../build/build_c2.sh` from the integrity-verified
  frozen chainB tree (jv_sieve.rs hash == the committed build record's);
  `../../build/patch_w8.py` (hash in `build_record.json`).
- Run: `../../run_c2.sh`, rotating arm order, one process at a time,
  non-isolated host (counted bitops are the metric; the CPU panel is
  indicative only).
- Dev-target pre-checks (t0000, t0101) preceded the run: LA ratios 0.4307
  / 0.4476, all gates green (`[pcc:unverified]`; the session log carries
  the entry).