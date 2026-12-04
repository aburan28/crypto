# Protocol: root-only per-node branching in the inherited-F4 binary decomposition solver

Frozen 2026-12-01 before any measurement of the new arms. Everything produced is [pcc:unverified].
Follow-up 2 of research/ic_f4_node_branching_20261201 (parent: per-node `ShrinkMost` at every node cost
3.0x-34x the word ops of `HighestFree` in 8/8 cells, 0 mismatches / 2560 attempts [pcc:unverified]).
Same scope: generic Koblitz K(a,n), one cold target per attempt, single host, one thread
(`RAYON_NUM_THREADS=1`), L0 development run, not an admitted Iso Lab measurement, no leaderboard row.

## Hypothesis
The parent's look-ahead cost and extra splits arise below the root, where the tree is large and the static
DegRevLex-aligned `HighestFree` order is cheap. A look-ahead used only where the number of nodes is tiny (depth 0, or
depths 0-1) pays its scoring cost a bounded number of times and may still choose a better first split.

## Arms (identical system, engine, budget; only `SolveOptions::split_rule` differs)
- `base`, `base2` (A/A): shipped `Auto` (= `HighestFree`).
- `root1` (new `SplitRule::ShrinkRoot(1)`, `SOLVER_SPLIT_RULE=shrink-root1`): `ShrinkMost` at split depth 0, `HighestFree` below.
- `root2` (`ShrinkRoot(2)`, `shrink-root2`): `ShrinkMost` at split depth < 2, `HighestFree` below.
- `freq`, `shrink` (parent arms) are re-run in the same binary as controls (same code path as the parent).
Depth = number of splits on the path from the solve root (thread-local counter, balanced around the serial split;
changes no counter). Look-ahead word ops are charged to the `bitop/v1` tally as in the parent.
Default unchanged: `ShrinkRoot` is only reachable via the env value or an explicit field; `base` word ops are compared with the parent's
`base` raw data (same seeds, same targets) for byte equality of `word_ops`.

## Instances, seeds, budget
Same 8 cells as the parent: (a,n) in {(0,13),(0,15),(1,15),(1,17),(1,19),(0,19),(0,23),(1,23)}, dim = ceil(n/3), m = 3,
40 targets/cell, 2 reps, seed panel {20261201}, node budget 3000, target stream and parent-arm shuffle stream unchanged
(so targets are identical to the parent's); the two new arms are inserted at positions drawn from a separate seeded SplitMix64 stream
(seed ^ 0x524F4F54 ^ cell constants). Raw failures retained.

## Metrics
Primary: counted word ops (native f4 + bitop tally), paired ratio arm/base per target (median over reps), geometric
mean per cell, 95% bootstrap CI over targets (2000 resamples, seed 7). Also solved/censored counts, root-set mismatch
count (hard gate as in the parent: non-censored arms return exactly base's roots; censored arms only roots in base's set),
splits. Wall time secondary. Total (sum) word-op ratio also reported.

## Predictions (frozen)
- P1 gate: 0 mismatches over all attempts.
- P2 A/A: base2/base word ops gmean = 1 within 1e-3 in every cell; `base` word_ops equal the parent's raw `base` rows.
- P3 (primary) root1 word-op gmean ratio <= 1.0 in >= 5 of 8 cells. Same for root2 (reported separately).
- P4 (the hoped win) in >= 1 cell the root-only arm has 95% upper CI < 1 for word ops. Prior: unlikely, since
  look-ahead at depth 0 costs one substitution per candidate variable (~dim*m variables) of the full system.
- P5 root1 <= 2.0x base word ops in all 8 cells (the penalty is bounded), root2 >= root1 in >= 5 of 8 cells.

## Kill criterion
Root-only branching is refuted if root1 AND root2 each have gmean word-op ratio > 1.0 in >= 4 of 8 cells (i.e. P3 fails for both)
and no cell has upper CI < 1. Then the line "choose the split variable by look-ahead" is closed for this system layout.
Any mismatch aborts the harness (P1 failure invalidates the arm).
