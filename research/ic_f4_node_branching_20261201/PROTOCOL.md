# Protocol: per-node split-variable choice in the inherited-F4 binary decomposition solver

Frozen 2026-12-01 before any measurement data. Everything produced is [pcc:unverified].
Generic Koblitz K(a,n) (n = 13..23), ONE target charged cold per attempt, no multi-target method,
no weak family. Single host, 3-4 vCPU shared VM, one thread (`RAYON_NUM_THREADS=1`), L0 development
run: not an admitted Iso Lab measurement, no leaderboard row.

## Prior art (grep of research/ and option docs; research-kb not available to this subagent)
- Static occurrence relabelling under HighestFree: research/ic_binary_unsat_cost_20261119 (refuted, 8/8 slower).
- Refuted nodes cheap, propagating-and-splitting nodes carry the cost: research/lit2026_w4_early_abort_20261011.
- `SplitRule::MostFrequent` / `MinTermWeight` exist (per node, ties to LOWEST index) and were measured only on an
  older engine (research/notes/index-calculus/RESEARCH_EXOTIC_COORDINATES.md s.17/18) and the HighestFree gain
  (RESEARCH_INHERITED_F4.md s.3.5). Not found: MostFrequent on the decomposition systems under the inherited
  engine with word-op accounting, nor a look-ahead (branch-shrink) rule.

## Candidate
Arms, identical system/engine/budget, only `SolveOptions::split_rule` differs (examples/ic_f4_nodebranch.rs):
- `base`: shipped (`Auto` -> `HighestFree`, static order: highest occurring free variable). `base2`: A/A.
- `freq`: existing `MostFrequent`, per node (highest occurrence count in the current system, ties lowest index).
- `shrink` (PRIMARY, new `SplitRule::ShrinkMost`, `SOLVER_SPLIT_RULE=shrink`): per node, the occurring free
  variable minimising total monomial count of the two substituted systems; ties highest index.
  Its look-ahead cost (substitutions of every candidate) is charged to the `bitop/v1` tally.
Caveat frozen here: the system layout (chain/interleaved order) is that of the shipped pipeline in all arms
(the layout is chosen by `chain_order_interleaved(HighestFree)`); the new rules are measured on that fixed system.

## Instances
Cells (a,n) in {(0,13),(0,15),(1,15),(1,17),(1,19),(0,19),(0,23),(1,23)}, dim = ceil(n/3), m = 3, factor
base `build_standard_subspace_factor_base`, targets [k]G, k from SplitMix64 (seed 20261201 xor cell constants,
the harness stream), 40 targets per cell, 2 repetitions per target, arm order shuffled per block by the same
seeded stream (seed panel = {20261201}; logical streams: target draw and arm shuffle share one SplitMix64 per cell).
Node budget 3000 reductions. Raw failures retained.

## Hard gate (per attempt)
Non-censored arms must return exactly the root set of `base` (verdict = roots empty or not); a censored arm
(node budget hit) may only return roots in the base set and is reported censored (ratio = lower bound).
`base` must not exhaust. Harness aborts on violation.

## Default-unchanged proof (before the run)
(1) `cargo test` filtered on split/early_abort tests in koblitz_groebner. (2) The shipped binary of
`ic_unsat_relabel` (built before the edit) and the rebuilt one run the base arm on K(1,17) and K(0,13)
(8 targets, seed 99, budget 2000); counters (word_ops, native, reductions, splits, propagations, infeasible, roots)
must be byte-identical. Existing variants/env values keep their meaning; `ShrinkMost` is reachable only via
`SOLVER_SPLIT_RULE=shrink` or an explicit field.

## Outcomes
Per attempt: wall ms, counted word ops (native f4 + bitop tally), reductions, splits. Per cell: median over reps
per target, paired ratio arm/base per target, geometric mean, 95% bootstrap percentile CI over targets
(2000 resamples, seed 7). A/A = base2/base. "Improving" = word-op and wall ratio upper CIs both < 1 and A/A CI
contains 1. Also report total (sum) ratio, censoring counts, UNSAT/SAT split.
Distance to rho: no matched ecbench arm for these solver-stage cells; scale reference as in 2026-11-19
(research/f4_f5_ecbench_20261019: f4-baseline vs rho-strong ~34x at n17, ~930x at n23); w = 0, 0.1, 1 not computed
(candidate is not an ecbench oracle); the solver-stage ratio is propagated to the relation phase only as a bound.

## Predictions (frozen)
- P1 gate: 0 mismatches over all attempts.
- P2 A/A: base2/base word ops = 1 within 1e-3 gmean, wall gmean in [0.97, 1.03] in every cell.
- P3 shrink improves word ops (upper CI < 1, including look-ahead charge) in >= 3 of 8 cells. Prior: unlikely
  (look-ahead cost is a full system substitution per candidate per node, vs. cheap-node tree of ~70 splits).
- P4 shrink reduces splits (gmean < 1) in >= 5 of 8 cells (look-ahead helps tree size even if not cost).
- P5 freq is slower than base in word ops in >= 6 of 8 cells (lowest-index tie and abandoning the DegRevLex-aligned
  variable hurt the inherited bases, per RESEARCH_INHERITED_F4 s.3.5).
- P6 no cell where shrink improves wall (upper CI < 1) AND the total relation-phase ratio < 0.9: i.e. no
  practically significant relation-phase gain. (Falsified if such a cell exists.)
