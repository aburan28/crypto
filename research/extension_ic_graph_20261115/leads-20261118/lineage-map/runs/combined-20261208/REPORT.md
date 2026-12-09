# Combined composition run (C1+C2+C3) — governing verdict of record (2026-12-08)

Cube-root goal 3's combined round (`../../PROTOCOL.md` §4: "if several cuts
pass their primaries, one combined run (all passing flags) with the same
gates; the combined verdict governs"). All three cuts had passed their
primaries: C1 `R_relations 0.932477` REDUCES (PR #7199), C2
`R_linear_algebra 0.436414` MATERIAL-REDUCTION (PRs #7242/#7261), C3
`R_relations 0.984879` REDUCES (PR #7296). Harness: OpenCode, model qwen4.
Every number here is `[pcc:unverified]`; no pcc claim is registered.

## Question

What is the counted cost of the combined recipe — STICK=1 (C1's
no-line-only Stickelberger parity screen) + W8=1 (C2's AddChain scalar
Wiedemann kernel certification) + SHAREDBFAST=1 (C3's SharedBFast
base-restricted rho pre-multiplication) — against the pre-cut baseline B
(the frozen chain tree with F-acc, no cuts), on the 128 frozen targets?
The three cuts touch different phases (C1/C3: relations; C2: LA), so the
combined verdict composes them; the run measures the composition in one
paired run with the same gates as the individual rounds.

## Method

Two arms per target (rotating order, one process at a time, non-isolated
host — counted bitops are the metric):

- **B (control)**: the frozen C1 record's `arm_bc_prepare` binary
  (`5d24a54d…`, hash-checked at run start against the committed build
  record) — the pre-cut baseline recipe. REPRODUCE gate: B's counted
  values equal the frozen C1 record's B rows on every target (the
  chain-binary reproduction PC0/PC1 is inherited from the C1 round's
  all-128 verification and re-anchored per target here).
- **X (candidate)**: `arm_combined_prepare` — the frozen chainB tree +
  `patch_w8.py` + `patch_sharedbfast.py` — with **STICK=1 + W8=1 +
  SHAREDBFAST=1** (`xflags.txt` records the flags at startup; the X arm's
  flags are read from the build record, so the record can never claim a
  flag the binary does not carry).

Gates per target: IDENTITY (X's dexact + quotient byte-identical to B's —
all three cuts preserve the outputs), NONCOST, RANK-amended (AMENDMENT_2
A2: certified rank value + kernel identity + scalar identity; the
checkpoint-structure equality is not required because the W8 cut suppresses
the lanczos checkpoint by design), W8-STRUCTURE (the ≤8 share ≥ 0.99),
W8-CERT (the independent orthogonality recount M·h == 0 mod l), and the
built-in descent control.

## The run history (preserved, not rewritten)

- Attempt 1's first launch died at t0031's extraction on the malformed
  TIMEFORMAT field ("9.:00", the t0089 class of the 2026-12-07 frozen
  run); the failure is preserved at `../combined-20261208-failed/` and the
  resume followed the frozen-run precedent (31 gated rows inherited, the
  rest rerun with strict `.time` validation).
- The resumed attempt 1 completed — but its consistency check flagged the
  relations side: the point estimate equalled the C1 verdict's exactly and
  the cohort relations sum equalled the C1 record's C-arm sum exactly —
  no C3 effect. Diagnosis: the runners' xflags conditional read the build
  record through an inline python missing `import json`; the suppressed
  NameError left SHAREDBFAST unset. The runner's own `xflags.txt`
  provenance line caught it. Attempt 1 is preserved as the labeled C1+C2
  composition measurement (`../combined-20261208-attempt1/`), where it
  serves as the composition consistency check (both of its point estimates
  reproduce the individual rounds exactly). The check is fixed (a grep on
  the build record), and attempt 2 — this run — is the protocol's combined
  arm.

## Governing verdict of record (analysis.json, bootstrap seed 20261231)

- **R_relations (X/B) = 0.918377, 95% CI [0.917555, 0.919204], median
  0.918376 → REDUCES** (frozen rule). The point estimate equals
  0.932477 × 0.984879 — the C1 and C3 verdicts — to six decimals: the
  composition consistency of the two independent relations effects,
  measured in one paired run.
- **R_linear_algebra (X/B) = 0.436414, 95% CI [0.434776, 0.438091],
  median 0.436422 → MATERIAL-REDUCTION** (frozen rule U < 0.8). The point
  estimate equals the C2 verdict's exactly (C1/C3 do not touch the LA
  phase).
- Cohort sums (bitops): relations B 133,658,553,247,814 → X
  122,749,003,062,020 (delta −10,909,550,185,794); LA B 13,270,131,674,794
  → X 5,791,271,386,650 (delta −7,478,860,288,144); descent identical
  (176,705,474,639,372 — the built-in control). The X relations sum equals
  the C3 record's W-arm sum exactly; the X LA sum equals the C2 record's
  W-arm sum exactly — every phase's combined value reproduces the round
  that owns it.
- R_front 0.874970; R_pipeline 0.943207;
  E2E_with_l1c1_descent 0.912887 [0.910426, 0.915380] (the frozen C1
  convention: front + C_l1c1).
- W8 certified 128/128 targets, 0 fallbacks, small8 share minimum 1.0;
  the orthogonality recount ok on every target; IDENTITY (dexact +
  quotient byte-identical) on every target.
- CPU_indicative ratio 0.9771 (non-isolated host; indicative only).

## Classification

**Engineering** (AGENTS.md §3): the counted cost of the named baseline
falls at the measured scope in both primaries; the ratios to the floor are
flat — the three cuts are known mechanisms (a parity screen, a scalar
Wiedemann certification, a per-B pre-multiplication hoist), ported from
arm A and the lane's own sieve. REDUCES / MATERIAL-REDUCTION are the
frozen decision rule's verdicts on the ratios; they are not advance
claims. No distance-to-rho recomputation (the §5a null-count gaps stay
open; no ranking is permitted or made).

## Reproduction and determinism

The control arm is the frozen record's own binary: every target's counted
values reproduce the frozen C1 B rows exactly (the REPRODUCE gate, all
128). The candidate arm's outputs are byte-identical to the control's on
every target (dexact, quotient, non-cost summary fields), so the phase
costs are the only differences, and the descent control plus the
phase-identity checks (relations X == the C3 record's W sum; LA X == the
C2 record's W sum) tie every phase of the combined recipe to the round
that owns it.

## Provenance

- Inputs: the reconstructed S1 tree (128/128 raw sha256 matches
  against the committed manifest); seeds from the lane's frozen nonce via `fresh-scaling-gen`.
- Candidate build: `../../build/build_combined.sh` (the frozen chainB tree
  with the matching `jv_sieve.rs` hash + patch_w8.py +
  patch_sharedbfast.py; all hashes in `build_record.json`); the frozen
  l1c1-cost lane source is unmodified.
- Run: `../../run_combined.sh` (attempt 2; the fixed xflags check),
  analyzer `../../exec_analyze_combined.rs`.
- Raw tree: 768 files, local-only custody
  (`/home/adamburan/work/scratch-cuberoot/cb-run3/out/`), manifest
  `RAW_MANIFEST_cb-run3.sha256`; no S3 on this host (the standing
  precedent).
- Host: AMD Ryzen Threadripper PRO 9975WX, rustc 1.98.0 (lane-pinned),
  one run process at a time.

## What this does not establish

- No pcc claim; not a validated row; no leaderboard or benchmark entry
  (the validation gate's artifacts are a separate round).
- No distance-to-rho recomputation (the §5a null-count gaps stay open; no
  ranking is permitted or made).
- The cube-root target itself (l^(1/3) total cost) is not reached: the
  combined recipe reduces the counted costs of the three phases, but the
  end-to-end composition (E2E 0.912887 against the pre-cut baseline) and
  the remaining phases are where the next rounds work. The goal-3 line
  stays open.