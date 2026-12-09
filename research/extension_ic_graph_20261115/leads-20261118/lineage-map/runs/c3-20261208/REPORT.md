# C3 (SharedBFast) composition run — verdict of record (2026-12-08)

Cube-root goal 3, cut C3: A's SharedBFast base-restricted rho
pre-multiplication (`src/cryptanalysis/jv_sieve_fast_m9.rs:959`) hoisted
from path B's per-line sieve loop to the per-B build, per
`../../PROTOCOL.md` H3 (the cut runs batched with C1). Harness: OpenCode,
model qwen4. Every number here is `[pcc:unverified]`; no pcc claim is
registered.

## Question

H3: does A's SharedBFast pre-multiplication — `N(B)(x)·rho(x)` computed
once per multi-line B at the base abscissae instead of per line — reduce
B's sieve cost on top of B's `SharedB`? The protocol's prediction:
`R_relations ≈ 0.99–1.00` ("expected magnitude small; it runs only
batched with C1"), because the pre-multiplication touches only the base
abscissae of the sieve's degree-4 array. The mechanism must be a pure
computation optimization: the relation outputs stay byte-identical, only
the charged relations work falls.

## Method

Two arms per target on the 128 frozen targets (rotating order, one process
at a time, non-isolated host — counted bitops are the metric):

- **K (control)**: the frozen C1 record's `arm_bc_prepare` binary
  (`5d24a54d…`, hash-checked at run start against the committed build
  record), C recipe (`STICK=1` + the lane flags).
- **W (candidate)**: `arm_c3_prepare` — the frozen chainB tree (its
  `jv_sieve.rs` hash matches the committed build record) + `patch_sharedbfast.py`, C recipe + `SHAREDBFAST=1`
  (batched with C1 per H3).

The port: `SharedB` gains the `r_base` array (empty = off);
`shared_for_b_fast` pre-multiplies the product at the base abscissae per
multi-line B (charged: the products by `mm()`'s hook — the same primitive
the per-line path charged with — plus `words(p + 2n)` for the base test
and the stores); `sieve_line_threshold`'s base step reads the product when
built. The cut applies only where the shared mechanism already fires
(`found.len() >= 2`); the flag-off path is behaviourally inert.

Gates per target: REPRODUCE (K's counted values == the frozen C rows),
IDENTITY (W's dexact + quotient byte-identical to K's), NONCOST (summaries
equal minus phases/rank_checks/wall), RANK (rank_checks equal,
wall-stripped), and the built-in controls: the LA phase and the descent
phase equal per target (C3 touches neither).

## Verdict of record (analysis.json, bootstrap seed 20261229)

- **R_relations (W/K) = 0.984879, 95% CI [0.984812, 0.984947], median
  0.984879 → REDUCES** (frozen rule: U < 1.0). The protocol's prediction
  was 0.99–1.00; the measured ratio sits below the predicted band — the
  prediction is frozen pre-data, the deviation is recorded, and the
  verdict comes from the rule, not the prediction.
- Cohort relations sums: K 124,633,539,358,842; W 122,749,003,062,020
  bitops; delta −1,884,536,296,822. The control's cohort sum equals the
  frozen C1 record's C-arm sum exactly.
- R_linear_algebra 1.000000 exactly; R_descent 1.000000 exactly — the
  built-in controls hold (the sums are equal on every target).
- R_front 0.986349; R_pipeline 0.994013;
  E2E_with_l1c1_descent 0.990673 [0.990394, 0.990951] (the frozen C1
  convention: front + C_l1c1).
- IDENTITY: dexact + quotient byte-identical on all 128 targets — the
  mechanism is a pure computation optimization, as designed.
- CPU_indicative ratio 0.9902 (non-isolated host; indicative only — the
  counted bitops are the metric).

## Classification

**Engineering** (AGENTS.md §3): the counted cost of the named baseline
falls at the measured scope; the ratio to the floor is flat — SharedBFast
is a known hoist optimization (per-B pre-multiplication), ported from arm
A. REDUCES is the frozen decision rule's verdict on the ratio; it is not
an advance claim. The effect is small in the sense H3 predicted (the
relations phase loses 1.5%), but the measured ratio lands below the
predicted 0.99–1.00 band — the honest reading is that the multi-line-B
share of this lane's cohort is larger than the prediction's static read
assumed; the per-target ratios are tight (the CI width is 0.000135), the
mechanism fires consistently, and the outputs are unchanged.

## Reproduction and determinism

The control arm is the frozen record's own binary: every target's counted
values (relations, front, descent, LA, public_sha256) reproduce the frozen
C rows exactly — the REPRODUCE gate on all 128 — and the cohort relations
sum equals the frozen record's C-arm sum. The candidate arm's outputs are
byte-identical to the control's on every target (dexact, quotient,
non-cost summary fields), so the relations delta is the only difference
between the arms, and the LA/descent controls confirm the cut touches
neither.

## Provenance

- Inputs: the reconstructed S1 tree (128/128 raw sha256 matches
  against the committed manifest); seeds from the lane's frozen nonce via `fresh-scaling-gen`.
- Candidate build: `../../build/build_c3.sh` (frozen chainB tree with the
  matching `jv_sieve.rs` hash; `patch_sharedbfast.py` hash, pre-patch
  driver + sieve hashes and the binary hash in `build_record.json`); the
  frozen l1c1-cost lane source is unmodified (its SOURCES.sha256 keeps
  verifying).
- Run: `../../run_c3.sh` (gates per target; controls.kv), analyzer
  `../../exec_analyze_c3.rs`.
- Raw tree: 768 files, local-only custody
  (`/home/adamburan/work/scratch-cuberoot/c3-run/out/`), manifest
  `RAW_MANIFEST_c3-out.sha256`; no S3 on this host (the C1/C2 precedent).
- Host: AMD Ryzen Threadripper PRO 9975WX, rustc 1.98.0 (lane-pinned),
  one run process at a time.

## What this does not establish

- No pcc claim; not a validated row; no leaderboard or benchmark entry
  (the validation gate's artifacts are a separate round).
- No distance-to-rho recomputation (the §5a null-count gaps stay open; no
  ranking is permitted or made).
- The combined C1+C2+C3 arm per PROTOCOL.md §4 (all three cuts passed
  their primaries) is the next round; its verdict governs.