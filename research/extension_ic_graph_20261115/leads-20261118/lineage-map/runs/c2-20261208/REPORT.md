# C2 (W8) composition run — verdict of record (2026-12-08)

Cube-root goal 3, cut C2: A's AddChain scalar Wiedemann tracker
(`src/cryptanalysis/jv_sparse_markowitz.rs`, `WiedemannTracker`) in the
weak-cover E(F_{p^6}) graph-IC lane's linear-algebra phase, ported into
path B's LA stage per `../../PROTOCOL.md` H2 and frozen pre-data in
`../../AMENDMENT_2_C2_W8.md`. Harness: OpenCode, model qwen4. Every number
here is `[pcc:unverified]`; no pcc claim is registered.

## Question

H2 (PROTOCOL.md): does A's AddChain scalar Wiedemann tracker reduce B's
linear-algebra counted bitops, given B's relation matrix keeps rows in
original sparse form with |coef| ≤ 8 (or l − coef ≤ 8) on ≥ 99% of entries?
LA is the only phase whose raw exponent (0.367) exceeds the l^(1/3) target
(0.323 width-normalized), so C2 is the exponent-relevant cut of the
lineage map. The protocol's pre-data prediction: if the W8-STRUCTURE gate
passes, R_linear_algebra ∈ [0.3, 1.0] (A's tracker took its LA to 0.097 of
the pre-R8 level, but B's rank stage is already 4.2× cheaper after lasmall).

The protocol's preliminary static read asked whether the large-prime
descent entries (`(l − b) % l`) reach the tracker. AMENDMENT_2 A1 answers
it structurally: the rows fed to the rank stage are the `projections`
built by `project()`, which refuses any nonzero large-prime column sum
(`Err("nonzero integer cofactor incidence")`) — the large-prime entries
live in the descent/target rows consumed after the kernel, which W8 never
ingests. The LA rows are witness sums of ±1 certificate terms.

## Method

Two arms per target on the 128 frozen targets (rotating order, one process
at a time, non-isolated host — counted bitops are the metric):

- **K (control)**: the frozen C1 record's `arm_bc_prepare` binary
  (`5d24a54d…`, hash-checked at run start against the committed build
  record), C recipe (`STICK=1` + the lane flags). It is the bit-identical
  binary that produced the C1 verdict.
- **W (candidate)**: `arm_c2w8_prepare` — the frozen chainB tree (its
  `jv_sieve.rs` hash matches the committed build record) + `patch_w8.py`, C recipe + `W8=1`.

The port (AMENDMENT_2 A4/A5): W8 is instantiated with A's frozen
parameters (surplus 4, failed_stride 8, max_checkpoints.max(32), seed
constant, columns = base.len()) and fed at the Tracker's own due
checkpoints — identical row sets in both arms, a paired algorithm
comparison. At each checkpoint W8 attempts first, charged inside the same
LinearAlgebra phase scope; the lanczos checkpoint runs only when W8 has not
certified (its suppression is the saving); W8's failed attempts are
charged overhead (the honest loss case). The kernel precedence is wd →
rank; W8's kernel is the canonical representative (h[columns−1] = 1), the
same convention `from_rank_certified_kernel` requires, so when both arms
certify they emit the same vector by uniqueness.

Gates per target (AMENDMENT_2): REPRODUCE (K's counted values == the
frozen C rows), IDENTITY (W's dexact + quotient byte-identical to K's),
NONCOST (summaries equal minus phases/rank_checks/wall/w8), RANK-amended
(certified rank value equal + scalar identity), W8-STRUCTURE (the ≤8 share
≥ 0.99, measured by the driver at first LA contact and re-checked by the
runner), W8-CERT (the independent orthogonality recount M·h == 0 mod l over
every row that reached the LA phase, for the kernel consumed), and the
built-in control R_relations == 1.0 exactly (W8 does not touch the
relations phase; any deviation invalidates the run).

## Verdict of record (analysis.json, bootstrap seed 20261223)

- **R_linear_algebra (W/K) = 0.436414, 95% CI [0.434786, 0.438092],
  median 0.436412 → MATERIAL-REDUCTION** (frozen rule: U < 0.8; inside the
  predicted band [0.3, 1.0]; the verdict comes from the rule, not the
  prediction).
- R_relations 1.000000 exactly — the built-in control holds: the relations
  sums are equal per target, and the cohort sum 124,633,539,358,842 equals
  the frozen C1 record's C-arm sum exactly (an independent cross-check of
  the control arm against the previous round's record).
- Cohort LA sums: K 13,270,131,674,794; W 5,791,271,386,650 bitops;
  delta −7,478,860,288,144.
- R_front 0.945824; R_pipeline 0.976239;
  E2E_with_l1c1_descent 0.962987 [0.961483, 0.964452] — the end-to-end
  effect bounded by the protocol as ~6% even at parity with A's ratio
  lands at −3.7% here. Correction (accounting class, no algorithm
  change): the first analysis computed this secondary field as
  front + descent + LA + C_l1c1, double-counting the LA phase (front
  already contains it) and adding descent on top of the C_l1c1
  substitution; the frozen C1 convention (PROTOCOL.md §4) is front +
  C_l1c1. The corrected value is 0.962987 (was 0.961846 [0.959055,
  0.964425]). The primary R_linear_algebra and every gate are
  unaffected; the results.tsv data is unchanged and the field is
  recomputed deterministically from it (same bootstrap seed).
- W8 certified 128/128 targets, 0 fallbacks. The W8-STRUCTURE gate's ≤8
  share is 1.0 on every target (min = mean = 1.0): the AddChain fast path
  covers every entry of every LA matrix on this lane; the runtime
  statistics are far above both the frozen criterion (0.99) and the
  disclosed reconstruction (0.99917). The orthogonality recount is ok on
  every target.
- CPU_indicative ratio 1.0142 (non-isolated host; indicative only — the
  counted bitops are the metric).

## Classification

**Engineering** (AGENTS.md §3): the counted cost of the named baseline
falls at the measured scope; the ratio to the floor is flat — W8 is a
known algorithm class (scalar Wiedemann with AddChain coefficient handling
and exact orthogonality certification), ported from arm A where it took
its LA from 447.35G to 43.35G on A's matrix family. MATERIAL-REDUCTION is
the frozen decision rule's verdict on the ratio; it is not an advance
claim. The bwiedemann c4 negative (block Wiedemann, sigma-basis BM, on the
nagao descent linear stage) is a different LA site and a different design;
it does not contradict this result, and this result does not settle that
site.

## Reproduction and determinism

The control arm is the frozen record's own binary: every target's counted
values (relations, front, descent, LA, public_sha256) reproduce the frozen
C rows exactly — the REPRODUCE gate on all 128 — and the cohort relations
sum equals the frozen record's C-arm sum. The candidate arm's non-LA
behaviour is byte-identical to the control's on every target (dexact,
quotient, non-cost summary fields), so the LA delta is the only difference
between the arms. The C1 round's A/A run established bit-identical
rebuilds on this host; the control here is not a rebuild but the record's
own binary.

## Provenance

- Inputs: the reconstructed S1 tree (128/128 raw sha256 matches
  against the committed manifest); seeds from the lane's frozen nonce via `fresh-scaling-gen`.
- Candidate build: `../../build/build_c2.sh` (frozen chainB tree with
  the matching `jv_sieve.rs` hash; `patch_w8.py` hash, pre-patch driver hash, patched-source
  hashes and the binary hash in `build_record.json`); the frozen
  l1c1-cost lane source is unmodified (its SOURCES.sha256 keeps
  verifying); the bin copy carries the one-line summary extension and the
  absolute `#[path]` rewrite (the build_chain.sh path-substitution
  principle).
- Run: `../../run_c2.sh` (gates per target; controls.kv), analyzer
  `../../exec_analyze_c2.rs` (validated end-to-end on a synthetic 128-row
  conversion of the frozen record before the run).
- Raw tree: 773 files, local-only custody
  (`/home/adamburan/work/scratch-cuberoot/c2-run/out/`), manifest
  `RAW_MANIFEST_c2-out.sha256`; no S3 on this host (the C1 precedent).
- Host: AMD Ryzen Threadripper PRO 9975WX, rustc 1.98.0 (lane-pinned),
  one run process at a time.

## What this does not establish

- No pcc claim; not a validated row; no leaderboard or benchmark entry
  (the validation gate's artifacts are a separate round).
- No distance-to-rho recomputation (the §5a null-count gaps stay open; no
  ranking is permitted or made).
- No claim about the combined C1+C2 arm yet: PROTOCOL.md §4 requires one
  combined run with the same gates when several cuts pass their primaries,
  and the combined verdict governs. That round, and C3 (SharedBFast), are
  the next steps of the goal-3 line.
- The LA phase remains the exponent-relevant cut's residual: at 0.436 of
  the control, LA is 1.9% of the W arm's counted composition
  (front + descent = 307,273,587,119,478 bitops), down from 4.2% in the
  control arm (13,270,131,674,794 / 314,752,447,407,622) — the relations
  phase now dominates, which is C3's and the combined arm's terrain.