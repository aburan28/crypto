# Root-only look-ahead branching in the inherited-F4 binary decomposition solver

2026-12-01. Everything here is [pcc:unverified]. Single shared dev VM, one thread, L0 development run, not an admitted
Iso Lab measurement: no leaderboard row, no replay certificate. Generic Koblitz curves, one cold target per attempt.
Preregistered in [PROTOCOL.md](PROTOCOL.md) (written before the run). Follow-up 2 of
`research/ic_f4_node_branching_20261201` (per-node look-ahead everywhere: 3.0x-34x slower [pcc:unverified]).

![root-only branching vs HighestFree](figure.svg)

## What was added
`SplitRule::ShrinkRoot(D)` in `src/cryptanalysis/koblitz_groebner.rs`: `ShrinkMost` look-ahead at split depth < D, the
default `HighestFree` below (`SOLVER_SPLIT_RULE=shrink-root1|shrink-root2`; depth is a balanced thread-local counter).
Default behaviour unchanged (`Auto` still resolves to `HighestFree`; counters `native_word_ops`, `reductions`, `splits` of `base`
equal the parent lane's in 640/640 attempts [pcc:unverified]). `examples/ic_f4_nodebranch.rs` gains arms `root1`, `root2`
(the parent's four arms and target stream are unchanged; the new arms are placed by a separate seeded stream).

## Result
Counted word ops, arm / base, geometric mean over 40 targets (median of 2 reps), 95% bootstrap CI; 3840 attempts, 0 gate
violations, empty stderr, 0 censored attempts for `base`, `root1`, `root2` [pcc:unverified]. `shrink`/`freq` are re-run parent controls
(they reproduce the parent table).

| cell | UNSAT | A/A | root1 word ops | root1 wall | root1 splits | root2 word ops | root2 wall | root2 splits | shrink | freq |
|:--|--:|--:|:--|--:|--:|:--|--:|--:|--:|--:|
| K(0,13) | 18/40 | 1.0000 | 1.069 (1.061-1.078) | 1.075 | 1.000 | 1.829 (1.807-1.849) | 1.783 | 1.908 | 34.00 | 24.01 |
| K(0,15) | 40/40 | 1.0001 | 1.068 (1.062-1.075) | 1.084 | 1.000 | 1.607 (1.568-1.651) | 1.710 | 1.736 | 3.42 | 9.65 |
| K(1,15) | 23/40 | 1.0000 | 0.998 (0.987-1.009) | 0.962 | 1.021 | 1.392 (1.349-1.438) | 1.412 | 1.534 | 3.15 | 8.41 |
| K(1,17) | 30/40 | 1.0000 | 1.012 (1.008-1.017) | 1.007 | 1.014 | 1.482 (1.436-1.530) | 1.471 | 1.634 | 3.09 | 15.08 |
| K(0,19) | 20/40 | 1.0000 | 0.991 (0.987-0.996) | 1.011 | 1.013 | 1.668 (1.661-1.675) | 1.679 | 2.014 | 18.86* | 17.56* |
| K(1,19) | 26/40 | 1.0000 | 0.996 (0.993-0.999) | 0.978 | 1.023 | 1.688 (1.681-1.693) | 1.655 | 2.036 | 22.84* | 18.02* |
| K(0,23) | 25/40 | 1.0000 | 1.021 (1.018-1.024) | 1.001 | 1.007 | 1.472 (1.441-1.512) | 1.442 | 1.554 | 3.00 | 2.73* |
| K(1,23) | 34/40 | 1.0000 | 1.012 (1.010-1.015) | 1.019 | 1.007 | 1.506 (1.460-1.556) | 1.505 | 1.634 | 3.21 | 5.66* |

(* = the control arm hit the node budget; its ratio is a lower bound.) Gap to matched rho: not computed (solver-stage cells,
no ecbench arm), as in the parent.

## Predictions
- P1 gate, 0 mismatches: met (3840 attempts, harness never aborted).
- P2 A/A: word-op gmean within 1e-3 in every cell: met (max deviation 7.6e-5). Second clause (`base` word ops byte-equal to the
  parent's raw rows): NOT met as worded, 411/640 equal. The differences are only in the `bitop/v1` tally part (native word ops, reductions,
  splits, targets equal in 640/640); the tally is not run-to-run deterministic: base vs base2 inside this run also differ in 478/640
  attempts, max relative difference 0.106%, same size as the parent-vs-this-run difference. So the clause was too strict; the effective noise floor of
  a single attempt's word-op count is about 0.1%.
- P3 (primary) root1 <= 1.0 in >= 5/8 cells: NOT met (3/8: K(1,15), K(0,19), K(1,19)); root2: 0/8.
- P4 some cell with upper CI < 1: met for root1 in K(0,19) (0.987-0.996) and K(1,19) (0.993-0.999). The size is 0.4%-0.9%, about 4-9x the
  0.1% tally noise floor but a wall-clock ratio of 1.011 (K(0,19), worse) and 0.978 (K(1,19)); K(1,19) total word-op ratio 0.996. This is a
  measured but marginal, single-host word-op reduction at n = 19 only; wall time is not consistently better, and 5 of 8 cells are slower.
- P5 root1 <= 2.0x everywhere: met (max 1.069); root2 >= root1 in >= 5/8: met (8/8).

## Kill criterion
First clause (root1 and root2 each > 1.0 in >= 4/8 cells): triggered (5/8 and 8/8). Second clause (no cell with upper CI < 1): NOT triggered
because of the two n = 19 cells above, so strictly the line is not killed, but the evidence is: depth 2 is a uniform 1.4-1.8x loss, depth 1
costs +1% to +7% in 5 cells and gains < 1% in 3, and splits do not shrink (root1 splits ratio >= 1.0 in every cell, so the look-ahead never
found a smaller tree). Per the repository rule, a sub-1% word-op change near the noise floor on one host is not a verified improvement
over the baseline [pcc:unverified].

## Files
`PROTOCOL.md`, `run.sh`, `analyze.py` (-> `results.json`, `figure.svg` via matplotlib), `raw/` (gitignored; sha256 of each file in `results.json`).
