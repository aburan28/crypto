# EXP-AMO-L2 — Riemann–Roch divisor APS

## Lead record

- **Lead:** L2, Riemann–Roch `L(mO)` norm-divisor APS.
- **Family:** Amadori-esque algebraic.
- **Status:** `frozen_design_unrun`; no experiment, implementation or
  measurement in this PR. All locally added statements are
  `[pcc:unverified]`.
- **Shared contract:** [EXPERIMENTS.md](../EXPERIMENTS.md) §0; seeds in
  [SEED_MANIFEST.json](../SEED_MANIFEST.json); machine card in
  [EXPERIMENTS.json](../EXPERIMENTS.json).

## Objective and mechanism

Replace the partitioned four-coordinate summation system with the
Riemann–Roch divisor membership system for `m=4` over
`y² = x³ + a x + b`:

- affine chart `f = y - q(x)`, `q(x) = αx² + s x + t`, `α ≠ 0`:
  `N_f(X) = q(X)² - (X³ + aX + b)`;
- `B=0` boundary chart: degree-`≤2` polynomial `q(x)` with distinct-root
  support, classified separately;
- degree-drop `α=0` and repeated-root/two-torsion/singular cases classified
  explicitly and never silently discarded or counted as distinct-x four-point
  solutions.

For four distinct finite points with distinct x-coordinates and zero signed
sum, `f` can be scaled so `f ∈ L(4O)`, and its norm has those four x-roots;
requiring the squarefree `N_f` to have all roots in the factor base is the
membership condition `N_f | F_V`. The exact chart bookkeeping and the
projective `L(4O)` basis `{1,x,y,x²}` must be checked against the native
line-divisor `m=3` specialization before using the system.

## Frozen inputs

- **Fixtures:** `P_toy` = `T101`, `T211`, `T1009` (see EXPERIMENTS.md).
  Each cell has its fixed public `(E,G,Q)`.
- **Base construction per seed:** for `seed_id ∈ {0,1,2}`, derive
  `base-selection` stream from `SEED_MANIFEST.json`; draw 16 pairs
  `(u_i,v_i) ∈ Z_r × Z_r` uniformly without replacement via rejection
  sampling; construct `R_i = [u_i]G + [v_i]Q`. Resample a point draw if its
  x-coordinate duplicates an earlier point or if it is the point at infinity.
  Record rejected draws and labels. Partition the 16 points into four
  ordered groups `V1..V4` of four by draw order.
- **Fixed base sizes:** total `s=16`, `d=4` per part, for all three toy cells.
  This makes exhaustive `C(16,4)=1820` subset checks and the existing
  Split4/Expanded4 arm on the same four parts finite and directly comparable.
- **No outcome-based reuse:** the three cells and three seeds are fixed here;
  do not substitute a curve or seed after seeing parity or cost.

## Arms and exactness procedure

1. **Exhaustive affine oracle (independent).** Over all four-element subsets
   of `V` and all eight nontrivial sign patterns (global negation fixed),
   check `ε1P1 + ε2P2 + ε3P3 + ε4P4 = O` by affine curve addition. Retain
   every accepted coordinate tuple, signs, labels `(u,v)`, `(A,B)`, and
   whether `B != 0 mod r`. Separately check the one-root-per-part subset
   `V1×V2×V3×V4` and its recovery `d=-A/B` with `[d]G=Q` when informative.
2. **L2 divisor solver (new Rust implementation).** Build the native
   `m=4` divisor/remainder system in variables `(α,s,t)` (or a
   chart-homogeneous equivalent), solve with the existing native F4
   (`f4_fp`) and finite-field root handling, extract all complete
   coordinate solutions, and verify each by affine group addition and
   exact chart membership. Enumerate all projective/boundary charts; keep
   outcomes for:
   - `α ≠ 0` squarefree quartic with four distinct roots in `V`;
   - `α = 0` degree-drop cases;
   - `B=0` degree-2 polynomial support (repeated x roots; record as boundary
     chart, not as a distinct-x four-tuple);
   - repeated-root/ordinate-zero/singular cases and any invalid/saturated
     solution.
   Report solve status (`complete`, `partial`, `timeout`, `error`) exactly.
   A solver timeout is not a parity pass.
3. **Existing Split4 and Expanded4 comparison arms.** On the same `V1..V4`
   and labels, run existing native arms; record their complete cross-part
   root sets and informative-recovery sets. Compare their cross-part set
   with the one-root-per-part subset of L2 and the affine oracle. Do not
   discard L2's additional within-part/straddling tuples: report them
   separately and include them in the full `V` comparison.
4. **Controls.**
   - `P101`-type tiny planted zero-sum and near-zero controls, including a
     duplicate-abscissa tuple, an ordinate-zero/two-torsion tuple, and a
     boundary `B=0` case; expected classifications are recorded before the
     call.
   - Re-run the affine oracle with the labels permuted and signs flipped;
     coordinate zero-sum set must match, informative `B` classification may
     change with labels and is recorded.
   - Independent replay of every accepted L2 tuple with the existing
     `aps_single_relation::replay`-style BigUint-affine checker or a second
     independent arithmetic implementation.

## Charged ledger and comparison

For every cell/seed/arm record the complete result record of EXPERIMENTS.md
§0. Charge: curve/index setup, label and base generation, rejection draws,
`F_V` construction, `N_f` construction, polynomial remainder, F4 equations
and elimination, root extraction, chart/boundary classification, affine
group checks, label/sign checks, recovery and final `[d]G=Q` check. Count
field additions/multiplications/squarings/inversions, group operations,
hash probes, solver counters, memory and wall/CPU if measured. The primary
cost comparison is `C_L2 / min(C_Split4, C_Expanded4)` on the same cell,
same base and same charged primitives; report component ratios separately.

## Frozen prediction and decision rules

- **Parity expectation:** on all three `P_toy` cells and all three seeds,
  the complete L2 coordinate and informative-recovery sets equal the affine
  oracle and the relevant cross-part Split4/Expanded4 sets, with zero omitted
  and zero extra accepted roots and all boundary cases classified.
- **Cost prediction:** complete charged cost is at most `1.05x` the better
  of Split4/Expanded4 at every cell and strictly below `0.90x` at at least
  one cell. If instead remainder solving raises charged cost to `>=1.10x`
  on three consecutive cells, record a clean negative for this formulation.
- **Kill/invalidation:** any complete-root mismatch, omitted root, silent
  chart omission, or charged cost `>=1.10x` on three consecutive cells
  stops the lead. A timeout/cap on a cell is incomplete, not a negative.
  Any positive gate requires a fresh held-out fourth cell and exact scalar
  replay; no exponent claim follows from toy cells.

## Implementation target and checks

Rust: reuse `src/cryptanalysis/prime_fast.rs`, `f4_fp.rs`,
`aps_single_relation.rs` (fixture/encoding conventions and tests) and
`examples/aps_single_relation_check.rs`; add the divisor builder/solver as a
Rust module or example with `#[cfg(test)]` controls and no Python entry
point. Before dispatch, commit exact source/protocol/manifest hashes; after
implementation run `cargo test --release --lib`, touched example tests and
the replay control. No benchmark/leaderboard/PCC update is authorized by
this protocol.

## Source notes and claim limits

The `m=3` line divisor is the worked specialization in
`research/aps_followup_20261028/`; the `L(mO)` presentation is the delta,
not a re-derivation of existing line or partitioned correctness studies.
Only the membership/solver presentation changes; mean decomposition supply
and yield conservation remain. No asymptotic, sub-rho, security or
novelty-absence claim is made here; all numbers and predictions are
`[pcc:unverified]`.

## Run record (2026-12-14)

Toy exact membership parity executed locally in standalone Rust; 9/9 cells exact against exhaustive affine oracle incl. cross-part, controls pass. Enumeration membership check only (not F4/Split4/Expanded4 cost comparison); duplicate-x vertical boundary caveat recorded. Full source/raw records: [run_20261214/L2/RESULTS.md](run_20261214/L2/RESULTS.md) and [RUN_REPORT.md](run_20261214/RUN_REPORT.md). All results `[pcc:unverified]`.

## Run record (2026-12-15, native root-crate execution)

Native execution of this protocol in the root crate (PR #8311): the whole-V
F4 solve and the charged cost comparison against the native Split4/Expanded4
arms, which the 2026-12-14 standalone run (enumeration-only) did not cover.
All results `[pcc:unverified]`.

### Provenance

- Source commit: `8030a9fc01180a0b83275a28f9065bf7708dbf9d` (binary built from
  this commit; working tree clean at build time except session logs). The
  record-producing code paths are identical to the cited commit; this PR's
  final commit additionally carries the `analyse` subcommand and the run
  records themselves.
- Protocol sha256: `046615f48aea4721c9976399795419ddc470bbb33a693da1ce06ff15c6dfac3b`.
- Seed manifest sha256: `284a18478ac8442abafa66dc0b09264fed612a21e5df12d860ca6ecfa1fba73e`.
- Host: local Linux 7.0.0-48-generic, AMD Ryzen Threadripper PRO 9975WX. No
  isolation tier; counted ops are the metric, wall time not claimed.
- Exact command: `./target/release/examples/aps_pair_root_join_check toy-parity
  --out research/prime_field_amadori_leads_20261214/runs/native-20261215/toy-parity
  --degree 24 --budget-ms 60000` (same invocation as the L4 record; the L2
  records are written by the same panel run).
- Raw records: `runs/native-20261215/toy-parity/` (`l2_full_*`, `l2_cost_*`,
  `l2_per_part_*` for all 9 cells; preserved attempts in
  `toy-parity-attempt1/`, `toy-parity-attempt2/`). Every file's sha256 is in
  `runs/native-20261215/RECORDS.sha256`.

### Parity (whole-V and per-part)

- Whole-V: 9/9 cells PARITY. The complete L2 verified-tuple set equals the
  exhaustive affine oracle over all C(16,4) subsets for every cell/seed
  (T101: 141/159/146, T211: 62/57/62, T1009: 24/11/13 zero-sum quadruples;
  F4 verdict `complete` in every cell, no timeout). Boundary classes all
  recorded: repeated_root, verified_informative, verified_uninformative_b0.
- Per-part: the L2 per-part verified set equals the Split4-verified set and
  the Expanded4-verified set in all 9 cells (`l2_per_part_*` records:
  `matches_split4=true`, `matches_expanded4=true`).
- Independent check: the parity gate is the exhaustive oracle comparison
  (every subset, every sign pattern); the whole-V oracle itself was validated
  by an independent Python re-derivation of the T101 rep0 base and brute-force
  enumeration (141 zero-sum quadruples, session log 2026-12-15).

### Charged cost comparison (the protocol's cost prediction)

Charged primitives: ledger field+group ops plus F4 row-reduction field
multiplications; base generation shared and not double-charged
(`l2_cost_*` records):

| fixture | rep | C_L2 | C_Split4 | C_Expanded4 | ratio vs best |
|---|---|---|---|---|---|
| T101 | 0 | 326062349 | 3066213 | 11618072 | 106.34 |
| T101 | 1 | 326651972 | 3132648 | 11631533 | 104.27 |
| T101 | 2 | 326213362 | 3115900 | 7751475 | 104.69 |
| T211 | 0 | 324863450 | 2936933 | 11702057 | 110.61 |
| T211 | 1 | 325977542 | 2938327 | 11694486 | 110.94 |
| T211 | 2 | 324999105 | 2920139 | 11694850 | 111.30 |
| T1009 | 0 | 326412146 | 2940012 | 11738210 | 111.02 |
| T1009 | 1 | 326289351 | 2921505 | 11742554 | 111.69 |
| T1009 | 2 | 326276359 | 2922436 | 11741354 | 111.65 |

Cost structure: 99.8% of C_L2 is the F4 row-reduction stage (e.g. T101 rep0:
325348625 of 326062349 field multiplications, 75173 F4 runs at solving degree
10; the per-part arms solve at degree 5). Ledger overhead is ~0.2%.

### Decision under the frozen rules

- **Parity expectation:** met (9/9 whole-V, 9/9 per-part against both native
  comparators, boundary cases classified).
- **Cost prediction:** falsified and recorded as a CLEAN NEGATIVE: charged
  cost is >= 1.10x the better native arm on 9/9 consecutive cells (104.3x–
  111.7x, far above the 1.05x prediction), so the predeclared clean-negative
  condition is met without tuning.
- **Kill/stop:** the charged-cost stop condition (>= 1.10x on three
  consecutive cells) is triggered; this lead's current protocol stops here.
  No timeout/cap was hit (every cell `complete`), so the stop is on the
  negative cost condition, not on an inconclusive cell.
- **Context (derived, not a claim):** L2 recovers the partition loss in
  relation supply — 141 vs 16 relations on the T101 rep0 cell (~8.8x more) —
  but the F4 solve of the whole-V system costs ~106x the per-part arm, so
  per relation L2 is ~12x more expensive than Split4 on the toy cells. The
  algebraic extension is verified exact; the F4 solver is what makes it lose.
  A native non-F4 RR-divisor solver is the open unlock (scale synthesis §4).
- **Claim limit:** no exponent, sub-rho or security claim follows. All
  numbers `[pcc:unverified]`.

### Readback (2026-12-15, closure audit by a parallel session, PR #8311)

An independent closure/readback audit read all 27 final L2 records and added
aggregate consistency checks: every cell's class histogram satisfies
`verified_informative + verified_uninformative_b0 = 48 × unique support count`
(675 supports, 32,400 verified roots, 192 B=0 roots on 4 supports, 32,208
informative roots on 671 supports; `final_checks` equals the informative root
count per cell). Its retrospective per-relation normalization confirms the
clean negative: `(C_L2/C_Split4)·(N_part/N_whole)` = 8.98–20.31 across the
nine cells (all lose even before useful-rank adjustment), the per-part L2 F4
row-reduction multiplications alone are 48.31–51.81x the entire recorded
Split4 counter, and raw-support break-even for any future solver is
`C_new < C_Split4 · N_whole/N_part` (T101 rep0 strict ceiling 27,021,002
recorded units). Two gate observations for future work (no effect on this
panel — all 18 verdicts were `complete`): the whole-V PARITY gate tests set
equality and `!timed_out` rather than `complete`, and the driver's per-part
gate ignores `stats.verdict`; a future completeness assertion should require
`complete` and no decode errors. The audit requests no rerun of the stopped
formulation; the stop decision and the original negative evidence stand.
