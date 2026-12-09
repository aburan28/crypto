# Composition of the unique non-overlapping cuts (frozen protocol)

Lane `lineage-map`, round of 2026-12-06. This protocol is frozen by the
commit that adds `SOURCES.sha256` at this path, **before any measured data**.
Every result will be `[pcc:unverified]`. No run has been executed at freeze
time; §7's commands are for the execution round.

## 1. Hypotheses and lead

The mechanism/overlap map ([`../README.md`](../README.md) §2–§3) identifies
three unique non-overlapping cuts that path A (the R10 hillclimb champion)
holds and path B (the relroots-through-qsplit lineage, current champion
configuration) does not:

- **H1 (C1, relations phase).** Porting A's Stickelberger parity screen and
  fused disc/Legendre squarefreeness
  (`jv_sieve_fast_m9.rs:1092 sqfree_and_disc_square`,
  `:1193 lines_for_b_frob_stickelberger_m9`, `:1140 FrobBasis`) into B's
  line enumeration reduces B's relations-phase counted bitops without
  changing any output byte. A's own measurement on A's cohort: R4 −1.8%
  relations, R10 −7.6% relations (`../../hillclimb_until_stall_20261126/REPORT.typ`
  §2–§3). Attenuation is expected in B because `qsplit` (quartic split) and
  `quadtab` (degree-1/2 Frobenius) already cut overlapping costs.
- **H2 (C2, LA phase).** A's AddChain scalar Wiedemann tracker
  (`jv_sparse_markowitz.rs:605`, `:472`) reduces B's linear-algebra counted
  bitops **iff** B's relation matrix keeps rows in original sparse ±1/±2
  form with `|coef| <= 8` (or `l − coef <= 8`) on ≥ 99% of entries. The
  gate is checked before any measurement; a gate failure records C2 as
  incompatible and stops that arm. A's own measurement: LA 447.35G → 43.35G
  on A's matrix (`REPORT.typ` R8 row). The `bwiedemann` F5 negative (block
  Wiedemann c4 net loss, `../bwiedemann/`) is recorded as context: it is a
  different design (block + sigma-basis BM vs scalar + AddChain + exact
  orthogonality) and does not settle H2.
- **H3 (C3, relations phase, small).** A's `SharedBFast` base-restricted ρ
  pre-multiplication (`jv_sieve_fast_m9.rs:961`) reduces B's sieve cost
  slightly on top of B's `SharedB` (`jv_sieve.rs:1174`). Expected magnitude
  small; it runs only batched with C1.
- **F-acc (accounting, every arm).** The `roots_by_incidence` modular
  counters are charged. `jv_sieve.rs:1120` returns
  `(Vec<Option<Vec<u64>>>, u64, u64)`; path A's callers take `.0` and drop
  both counters (`jv_extension_anchored_dlp.rs:1478,2756`,
  `jv_sieve_fast_m9.rs:1902`, `jv_extension_deferred_pair_dlp.rs:630`,
  `jv_extension_quadratic_pair_dlp.rs:491`,
  `jv_extension_remainder_dlp.rs:342`, `jv_extension_sparse_dlp.rs:396`).
  The 2026-12-04 audit recorded the consequence: absolute costs and
  exponent fits stayed lower bounds. This protocol charges both returned
  counters (modular additions and the second u64, per their producer
  semantics) in every arm of every run, on both sides of the comparison.

## 2. Frozen inputs

- **Targets:** the 128 measured targets of `../l1c1-cost/` run 1, same
  public inputs and collect seeds, checked against run 1's `RAW.sha256.part*`
  (the lane's standard custody check). t0000/t0001 may be development
  targets; they are remeasured in the frozen run.
- **Arm A (incumbent):** the qsplit run's arm B configuration —
  `RELROOTS=1 FROBSPLIT=1 INVTAB=1 FDSQ=1 LASMALL=1 DIVLEAD=1 QUADTAB=1
  FQKARA=1 QSPLIT=1 DEGSKIP=1` — with the nagao-nof4 L1+C1 descent and the
  counted linear stage (`../qsplit/PROTOCOL.md` §3;
  `../nagao-nof4/PROTOCOL.md`). Arm A's hash is checked against
  `../qsplit/runs/build.out`.
- **Arm B:** arm A plus cut flags, one cut at a time and then the combined
  winner: `STICK=1` (C1), `W8=1` (C2), `SHAREDBFAST=1` (C3). Flags are
  read through the lane's `OnceLock` env pattern; without the flag the
  patched binary runs the arm A code exactly.
- **Build:** `../l1-steps-2-3/build/{fetch.sh,assemble.py}` assembly from
  `fcda1e22` + `11c9a031` (both present in the object store at freeze time; `git cat-file -t` returns commit), lane
  patches applied in the qsplit order, then the cut patches.
  `RUSTUP_TOOLCHAIN=1.98` (the lane's pinned toolchain). **Prerequisite:**
  the execution host must have 1.98 installed; the 2026-12-06 analysis host
  has only stable 1.100.1, recorded as a run prerequisite, not a blocker of
  this protocol.
- **Order:** A then B at even positions, B then A at odd positions; one
  process at a time; local only, build at `-j 1`, no paid compute, no
  network (the lane's standing rule).

## 3. Gates (any failure means STOP; no verdict)

- **IDENTITY (KILL-CORRECTNESS):** on every target, every output file of B
  except `pipeline.summary.json` is byte-identical to A's; B's summary
  equals A's once `phases`, `rank_checks` and the wall field are removed.
- **RANK (KILL-RANK):** B's `rank_checks` equal A's in full once every key
  ending in `wall_ns` is removed.
- **PC1:** arm A's summary equals the qsplit run's committed arm B values
  (costs and timings removed).
- **PC0:** on the first 2 targets, the patched binary without the cut flags
  gives outputs and phase costs identical to A's.
- **SCREEN-SELFTEST (C1-specific):** the parity self-test is ported to B's
  line structure: for a frozen plane sample (≥ 1,024 planes, the A sample
  size), the screened line set equals the unscreened line set exactly
  (A's gate was 507/507 exact line matches; the B sample count and seed are
  frozen in `run.sh` at execution time before the run).
- **W8-STRUCTURE (C2-specific, checked before measurement):** every
  relation row reaching the LA phase is checked to be in original sparse
  ±1/±2 form, and the share of entries with `|coef| <= 8` or `l − coef <= 8`
  is recorded; the arm proceeds only at ≥ 0.99 (A's `accum_small_coef_mod_l`
  assumption) and the exact-orthogonality certificate `M·h == 0 mod l` is
  required on every target.
  *Preliminary static read (2026-12-06, not a gate pass):* B's descent-row
  construction at `jv_sieve.rs:2536` pushes `(small, (l - b) % l)` — the
  large-prime coefficient `−b mod l`, outside A's AddChain range — while
  the descent terms themselves are ±1 (`jv_sieve.rs:2532-2534`). The run50
  solve-work records report `row_weight: 9.0` for the matrix handed to the solver
  (`runpod-deferred-pair-20261117-50/original-ic.raw.json`), consistent
  with small-integer relation rows, but the gate must distinguish the
  relation matrix (W8's input) from the descent/target rows, and verify
  which rows actually reach `observed_solve`/`wiedemann_u64`. If large
  coefficients reach the tracker, C2 is recorded incompatible or the
  AddChain is extended to the large-prime columns at a charged cost —
  decided by the gate's measurement, not by this note.
- **F-ACC:** every arm emits the `roots_by_incidence` counter totals per
  target; a run whose outputs lack them is invalid.

## 4. Endpoints and decision rule (`analyze.py`, written in the execution
round; std-only Rust or the lane's Python analysis pattern is acceptable
here only because it analyzes frozen run outputs, not computes research
results)

Ratios are ratios of sums over targets, with a paired cluster bootstrap 95%
interval (20,000 resamples; the bootstrap seed is frozen in `run.sh` at
execution time, following the lane's date-seed convention).

- **Primary (C1/C3 arm): `R_relations`** = Σ relations(B) / Σ relations(A),
  counted bitop/v1 with F-acc charged on both sides. MATERIAL-REDUCTION if
  U < 0.8; else REDUCES if U < 1.0; else INCREASES if L > 1.0; else
  INCONCLUSIVE (the lane's standing rule).
- **Primary (C2 arm): `R_linear_algebra`**, same rule.
- **Secondary:** `R_front`; `E2E_with_l1c1_descent` (front + run 1's
  counted `C_l1c1` for both arms); `R_total`; `CPU_prepare_indicative`
  (indicative only, non-isolated host); distance-to-rho deltas reported
  **only as lower bounds** while the §5a null-count gaps stay open, never
  as a ranking.
- **Combined arm:** if several cuts pass their primaries, one combined run
  (all passing flags) with the same gates; the combined verdict governs.

## 5. Predictions made before the data

- C1: `R_relations` ≈ 0.93–0.98 (A's screen is −7.6% on A's relations; B's
  chain already absorbed part of the same costs through qsplit/quadtab, so
  attenuation toward 1 is expected). C1 alone does not move the end-to-end
  composition by more than ~4% even at A's full relations effect, because
  relations are 62% of the 1.612e12 composition.
- C2: unknown until the W8-STRUCTURE gate reports. If the gate passes,
  `R_linear_algebra` ∈ [0.3, 1.0]: A's tracker took its LA to 0.097 of the
  pre-R8 level on A's matrix, but B's rank-check stage is already 4.2×
  cheaper after `lasmall` (441.59e9 → 104.66e9, `../lasmall/runs/results.tsv`)
  and `lacscale` applied a further 0.9005; the LA phase is 6% of the
  composition, so the end-to-end effect is bounded by ~6% even at parity
  with A's ratio.
- C3: `R_relations` ≈ 0.99–1.00 (the pre-multiplication touches only base
  abscissae of the sieve's degree-4 array).
- The verdict comes from the rule, not from these predictions.

## 6. Stop conditions

- Any gate failure on any target: STOP, no verdict, record which gate.
- C1 IDENTITY failure: the cut is recorded incompatible (screened-out
  partitions are not provably impossible in B's line structure), C2/C3 may
  still run.
- W8-STRUCTURE failure: C2 recorded incompatible before measurement; C1/C3
  still run.
- A build that cannot reproduce arm A's PC1 within tolerance: STOP and fix
  the assembly before any arm runs.

## 7. Commands (execution round)

```
# prerequisites: rustup toolchain 1.98 installed; SCRATCH and OUT dirs exist
S1=<l1c1-cost run-1 scratch> SQ=<qsplit run scratch> S=<empty dir> bash run.sh
```

`run.sh` (written in the execution round) checks `SOURCES.sha256` at this
path, the frozen binary hashes, and the run-1 input hashes, then builds arm
B, runs the arms in the §2 order, checks the §3 gates and runs
`analyze.py`. As in the sibling lanes, the frozen run remeasures the
development targets; all development data is discarded.

## 8. Relationship to the goal

This protocol is the registered next step of cube-root goal 3
(`docs/ACTIVE.md`, 2026-12-04 07:30 UTC decision). It moves the current
frontier (E2E mean 1.612e12 bitops per p1009 target; relations 62%, descent
31%, LA 6%; distance to rho 0.0104 at p1009, lower bound —
`docs/ACTIVE.md` pinned state, `[pcc:unverified]`) toward the l^(1/3)
total-cost target by acting on the two phases whose exponents or shares
still bind: the relations phase (62% share, exponent 0.258) and the LA
phase (exponent 0.367, 0.323 width-normalized). No rho/BSGS solver arm is
involved; rho stays the matched reference. The curve family stays
generic-j (no j=0/j=1728 automorphism shortcuts; `../fresh-scaling/gen/src/gen.rs:117-124`).
