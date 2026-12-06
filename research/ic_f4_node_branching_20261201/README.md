# Per-node split-variable choice in the inherited-F4 binary decomposition solver (refuted)

2026-12-01. Everything here is [pcc:unverified]. Single shared dev VM, one thread, not an admitted Iso Lab
measurement: no leaderboard, no `benchmarks/` row, no replay certificate. Generic Koblitz curves, one target
charged cold per attempt, no multi-target method, no weak family.

## Result

**Negative.** Choosing the split variable per node instead of the static `HighestFree` order is exact
(0 verdict or root mismatches in 2560 attempts, harness never aborted, empty stderr) but makes the solver stage
slower in 8 of 8 cells, for both rules tested: the existing per-node `MostFrequent` (`freq`) and a new per-node
look-ahead `ShrinkMost` (`shrink`: split on the variable whose two substituted branches leave the fewest
monomials; its look-ahead substitutions are charged to the `bitop/v1` tally). Counted word ops, arm / base,
geometric mean over 40 targets (median of 2 reps per target), 95% bootstrap CI over targets, `base` = shipped
`Auto` (= `HighestFree`) on the identical system:

| cell | UNSAT targets | A/A word ops / wall | shrink word ops | shrink wall | shrink splits | freq word ops | freq wall |
|:--|--:|:--|:--|:--|--:|:--|:--|
| K(0,13) dim 5 | 18/40 | 1.0000 / 1.008 | 34.00 (33.00-34.97), 0/80 cens. | 31.35 (30.39-32.42) | 14.53 | 24.01 (23.02-25.01), 0/80 cens. | 18.72 (17.87-19.55) |
| K(0,15) dim 5 | 40/40 | 1.0001 / 1.001 | 3.42 (2.85-4.26), 0/80 cens. | 4.06 (3.36-5.09) | 2.16 | 9.65 (8.07-11.40), 0/80 cens. | 9.68 (8.33-11.21) |
| K(1,15) dim 5 | 23/40 | 1.0000 / 1.016 | 3.15 (2.60-4.04), 0/80 cens. | 3.45 (2.89-4.37) | 2.09 | 8.41 (6.73-10.72), 0/80 cens. | 8.75 (7.11-10.83) |
| K(1,17) dim 6 | 30/40 | 1.0000 / 1.012 | 3.09 (2.74-3.61), 2/80 cens. | 3.35 (2.97-3.89) | 2.17 | 15.08 (11.65-19.23), 50/80 cens. | 14.30 (11.38-17.72) |
| K(0,19) dim 7 | 20/40 | 1.0000 / 0.996 | 18.86 (17.81-19.90), 80/80 cens. | 17.85 (17.06-18.59) | 8.42 | 17.56 (17.20-17.93), 80/80 cens. | 14.18 (13.67-14.68) |
| K(1,19) dim 7 | 26/40 | 1.0000 / 1.007 | 22.84 (22.44-23.23), 80/80 cens. | 21.70 (21.12-22.26) | 9.22 | 18.02 (17.59-18.41), 80/80 cens. | 15.12 (14.66-15.59) |
| K(0,23) dim 8 | 25/40 | 1.0000 / 1.007 | 3.00 (2.87-3.16), 8/80 cens. | 3.33 (3.14-3.53) | 1.96 | 2.73 (2.24-3.37), 78/80 cens. | 2.71 (2.25-3.34) |
| K(1,23) dim 8 | 34/40 | 1.0000 / 1.034 | 3.21 (3.03-3.43), 8/80 cens. | 3.57 (3.34-3.84) | 2.13 | 5.66 (4.57-7.04), 80/80 cens. | 5.29 (4.35-6.50) |

"cens." = the arm hit the 3000-reduction node budget (base never did), so its cost is a lower bound and its
ratio a lower bound on the slowdown. `shrink` is 3.0x to 34x slower; it needs about 2x the splits where
it finishes (2.0 to 2.2x at n = 15, 17, 23 where it mostly completes) and about 8 to 15x (censored) elsewhere,
so the monomial-count look-ahead does not find better variables than the static order: the
loss is not only its scoring overhead. `freq` is worse still where comparable. No cell meets the decision rule
(word-op and wall upper CIs below 1, A/A contains 1): 0 of 8 for both arms.

Where `shrink` is most nearly competitive (n = 15, 17, 23: 3.0 to 3.4x), the ratio is still far from 1. The
relation phase of the pipeline is this solver stage, so the effect on it is the same ratio: it moves
the distance to rho away, not toward it.

### Distance to rho

No row improves, so the distance does not shrink; the solver stage grows by at least the ratios above. For
scale only (different factor bases, cold full-DLP rows not matched to these cells; same reference as
research/ic_binary_unsat_cost_20261119): `research/f4_f5_ecbench_20261019/README.md` records f4-baseline vs
rho-strong solve medians 91.3 vs 2.68 ms at n17 (about 34x) and 2592.7 vs 2.78 ms at n23 (about 930x); the
candidate rules would multiply the first gap by at least 3x. The `ecbench band` weights w = 0, 0.1, 1 were not computed:
no matched ecbench arm exists for the candidate (it is not an ecbench oracle), so there is nothing to band.
Unit here: `bitop/v1` word ops of the solver stage only.

## Predictions and outcomes (frozen in PROTOCOL.md before the run)

| id | prediction | outcome |
|:--|:--|:--|
| P1 | 0 verdict/root mismatches | **held**: 2560 attempts, no abort, no stderr |
| P2 | A/A word ops 1.000 +-1e-3, wall gmean in [0.97, 1.03] in every cell | **partly falsified**: word ops 1.0000 to 1.0001 in all cells; wall A/A 0.996 to 1.034, K(1,23) = 1.034 is outside the band (all others inside) |
| P3 | shrink improves word ops (upper CI < 1) in >= 3 of 8 cells | **falsified**: 0 of 8 |
| P4 | shrink reduces splits (gmean < 1) in >= 5 of 8 cells | **falsified**: 0 of 8 (ratios 2.0 to 14.5) |
| P5 | freq slower than base in word ops in >= 6 of 8 | **held**: 8 of 8 |
| P6 | no cell with shrink wall upper CI < 1 and total ratio < 0.9 | **held** |

## Default behaviour unchanged (proof)

- `SplitRule::ShrinkMost` is a new variant, reachable only by `SOLVER_SPLIT_RULE=shrink` or an explicit
  `SolveOptions::split_rule`; `split_rule_default()` returns `Auto` when the variable is unset, and the
  only other edit to existing code is adding the variant to the "no extra scan charge" list in `choose_split`.
- Before/after: the `ic_unsat_relabel` example built from the original source (copy kept at
  `raw/ic_unsat_relabel.old`) and rebuilt from the edited source gave byte-identical `base` rows (ms removed) on K(1,17)
  and K(0,13), 8 targets, seed 99, budget 2000: 16 rows, SHA-256 c4ee5013...5fd1 for both (`raw/before_base.txt`,
  `raw/after_base.txt`). The original source is saved as `raw/koblitz_groebner.rs.orig`
  (SHA-256 38a21fef...8983).
- `cargo +1.98 clippy --release --lib --example ic_f4_nodebranch -- -D warnings`: clean (raw/clippy.log);
  `rustfmt --edition 2021 --check` clean on both files.
- NOT run: the existing split/early_abort unit tests. `cargo test --release --lib koblitz_groebner` fails to compile the
  lib test target on 2 type errors (E0308, `popcounts(b)` given a u128) in src/cryptanalysis/ic_boundary.rs:23518, a file
  this lane did not touch (raw/test.log). The before/after counters above are the only default-unchanged evidence;
  the coordinating session should run the tests once ic_boundary.rs compiles.

## Deviations and caveats

- Scale: 40 targets x 2 reps (not 60 x 3 as in 2026-11-19) to fit the 60-minute wall budget; node budget 3000.
- A/A wall in K(1,23) is 1.034 (CI 1.011-1.059): the host was shared with a compile and another lane, so wall
  has a noise floor of about 3%; the word-op counts are deterministic and unaffected.
- The system layout (shipped chain/interleaved order, chosen for `HighestFree`) is kept fixed in all arms. A
  full-pipeline run of the new rule would lay the system out differently; that was not measured.
- Verdicts here are the full root set of the raw Semaev/descent system (all-roots mode), as in 2026-11-19; the
  first-witness stop and node oracle are not exercised.
- `freq` ties go to the lowest index and `shrink` ties to the highest; a `freq` variant with highest-index
  ties, MinTermWeight, and other look-ahead scores (propagation count, degree-3 pivot count) were not tested.
  research-kb was not available to this subagent; prior art was grep-checked only (list in PROTOCOL.md).
- Censored attempts: soundness-only gate (roots must be inside the base set); the 1374 completed non-base attempts (546 censored)
  matched `base` exactly.
- New files outside the lane directory: `examples/ic_f4_nodebranch.rs`; edit to `src/cryptanalysis/koblitz_groebner.rs`
  (variant, env value, scoring branch).

## Files

PROTOCOL.md, run.sh, analyze.py, results.json (derived), figure.svg, .gitignore (raw/ ignored, 9.8 MB).

Raw SHA-256:
- a0_n13.jsonl 9aad602dd20c93fc80cb81510c92bfdad01ccf235170fbeb815258ac5787d6ab
- a0_n15.jsonl cbdae28c610bc87bfe1c96ef2b62d88a3aecdf907e8b848032db2e3dc082f826
- a0_n19.jsonl 2b0a4af38477efa4cf40541fc59be8bb0dd9bc179459c48a9ed3b30ac7849d79
- a0_n23.jsonl 618bbffc1cc2cb36a8d22096607130568755965bd1b5d249e93c07f777de0c97
- a1_n15.jsonl 70d735666458d858aba4fa1fd317c6f22669fe1a76a884dfa9b1151f9c47850e
- a1_n17.jsonl 0b1c59975a1f8780bcfdb3ddfd1cfcc51294c1e31d3ec7d05742d0d90fdc792f
- a1_n19.jsonl f9783cb794cbb843ca1f176eee2124b7a7a93bd0d765c2151d0bfb64b9a1cd6a
- a1_n23.jsonl c70937b8ce4b786d767a154e5d1954f28051332762b309a579512eee3d9bd442

## Reproduce

```
CARGO_INCREMENTAL=0 cargo build --release --example ic_f4_nodebranch   # from /home/user/crypto
research/ic_f4_node_branching_20261201/run.sh      # about 30 minutes single thread
python3 research/ic_f4_node_branching_20261201/analyze.py
```
