# Where the w-walk's constant above matched rho comes from (2026-12-01)

Every number below is **[pcc:unverified]**: computed from existing records by
[`decompose.py`](decompose.py), no new run, no claim filed. No improvement is claimed; this
explains a distance. Figure: [`figure.svg`](figure.svg). Table: [`decomposition.md`](decomposition.md)
and [`decomposition.json`](decomposition.json).

## Method

Inputs (48 measured, non-warm-up runs per arm; 24 warm-up runs dropped), sizes 36 (the G0 re-run of
the parent spec), 44 and 48 bits, all from `../ic_ladder_wwalk_4448_20261201/sessions/`:

| bits | file | SHA-256 |
|--:|:--|:--|
| 36 | `G0-P36/records.jsonl` | `41e8a8cc38fa55c16678a6a7c093966a994e38e1fadf7467ad483877bed96cc1` |
| 44 | `pod/test/P44/records.jsonl` | `719d3d8c8f1f0e82c5b195799b508b9b515b7114f0c125e9bf3e286279387382` |
| 48 | `pod/test/P48/records.jsonl` | `a5fcdb637e3370e7e049e9a393bde881aa847f9d8b79b92759098a90ef7e5d55` |

**40 bits is not decomposed:** the parent's `results/test/P40/records.jsonl` is only a pointer to S3
(`records.jsonl.pointer`); no local copy exists, so I did not fetch or invent it.

Fields the records carry (verified by reading them):
- `cost.total_gae`, and per phase `phases[].{adds,doubles,scalar_mults,gae,native,work_native}`.
- rho-neg: phases `setup`, `search`, `internal_verification`; `counters.{steps, look_ahead_additions,
  start_additions, cycle_escape_doublings, distinguished_points, walks, walk_operations}`,
  `detail.expected_steps` (= sqrt(pi r / 4), the negation-map floor).
- w-walk: phases `factor_base`, `oracle_setup` (the table build; `work_native.table_insert_attempts`),
  `relations` (the probing walk; `native.{trials, walk_steps, probe_hits, free_rows_emitted, relations}`),
  `linear_algebra`, `verify`; `detail.decomposition.hit_rate`.
- Not carried: the table's final size, the collision count at each step, false-collision counts, or
  the per-step cost in field operations beyond `detail.counted_field_ops` (total only). The build's
  stopping point is therefore inferred from `oracle_setup.gae` (one add per step, identities aside).
  Each add and double is one GAE; hash inserts and lookups are unpriced for the w-walk
  (`cost.unpriced`), canonicalisations unpriced for rho.

Components (all in units of sqrt(r), mean over runs, w = 0): rho = walk steps + look-ahead adds +
other (starts, escape doublings, set-up, verify); w-walk = table build up to T = x sqrt(r), table
growth beyond T (the grow rule), the probing walk, other (factor base, verify, linear algebra:
below 0.001 everywhere). "Model" columns: a birthday model with negation folding, in which the
k-th free row appears at n = sqrt(r G_k), G_k ~ Gamma(k, 1); the build stops at max(x, n) with
k = 1 (c1) or 2 (c2); a probing walk hits the table at rate 2n/r per step. Monte Carlo, fixed seed.

## Decomposition (S = mean counted GAE / sqrt(r), w = 0) [pcc:unverified]

| bits | arm | S total (+- se) | build or walk steps | growth beyond T | probe / look-ahead | other | model build + probe | ratio to rho-neg |
|--:|:--|--:|--:|--:|--:|--:|--:|--:|
| 36 | rho-neg | 1.101 (0.073) | 1.060 (floor 0.886) | - | 0.035 | 0.005 | - | 1.00 |
| 36 | wwalk-c1 | 1.532 (0.076) | 1.023 | 0.323 | 0.509 | 0.000 | 0.985 + 0.562 | 1.39 |
| 36 | wwalk-c2 | 1.827 (0.086) | 1.382 | 0.482 | 0.444 | 0.001 | 1.370 + 0.399 | 1.66 |
| 44 | rho-neg | 1.104 (0.067) | 1.066 (floor 0.886) | - | 0.035 | 0.002 | - | 1.00 |
| 44 | wwalk-c1 | 1.474 (0.079) | 0.963 | 0.263 | 0.511 | 0.000 | 0.985 + 0.562 | 1.34 |
| 44 | wwalk-c2 | 1.853 (0.082) | 1.477 | 0.577 | 0.376 | 0.000 | 1.370 + 0.399 | 1.68 |
| 48 | rho-neg | 0.970 (0.081) | 0.938 (floor 0.886) | - | 0.031 | 0.001 | - | 1.00 |
| 48 | wwalk-c1 | 1.755 (0.099) | 0.986 | 0.286 | 0.768 | 0.000 | 0.985 + 0.562 | 1.81 |
| 48 | wwalk-c2 | 1.764 (0.068) | 1.340 | 0.440 | 0.423 | 0.000 | 1.370 + 0.399 | 1.82 |

(wwalk-c2-x06 is in `decomposition.md`: 1.98 / 1.88 / 1.74 at 36 / 44 / 48.) Ratios are ratios of
means, not the paired ratios of `analysis/results.md`; per-run sd is 0.5 to 0.7, so se is 0.07 to
0.10 and the 44-to-48 change of c1 (1.47 to 1.75) is within about 2 se of noise.

## What this says

1. **Cost per step is not the gap.** Every w-walk step is one group addition (1 GAE); rho's is
   1 addition plus about 3 % look-ahead additions (0.031 to 0.035 of S). Unpriced hash work is in
   neither column. The gap is **more steps**, not dearer ones. [pcc:unverified]
2. **Rho needs one collision; the w-walk needs a build collision and then a probe.** Rho-neg's
   floor is the first-collision value sqrt(pi)/2 = 0.886; measured walk steps are 0.94 to 1.07
   (distinguished-point overshoot, 6 % at 48 bits, 20 % at 36 and 44). The w-walk does not store
   walks that can meet the target: it first builds a table until its own free rows exist
   (c1: one row, first-collision wait 0.886; c2: two rows, second-collision wait 1.329), then runs a
   second walk that hits the table at 2n/r per step. The model reproduces the totals
   (c1 1.55 against 1.47 to 1.75 measured; c2 1.77 against 1.76 to 1.85). [pcc:unverified]
3. **Dominant term: the table build, 0.96 to 1.48 sqrt(r), 55 to 80 % of the cost** (c1: 0.96 to
   1.02 of 1.47 to 1.75; c2: 1.34 to 1.48 of 1.76 to 1.85). It is almost all the wait for free rows,
   not the preset size x: growth beyond T is 0.26 to 0.58. For c2 the build alone, 1.34 to 1.48,
   already exceeds rho's whole cost 0.97 to 1.10, because the second row costs 1.329 against 0.886
   (a factor 1.5). The probing walk adds 0.38 to 0.77 (model 0.40 to 0.56). [pcc:unverified]
4. **Intrinsic or choice?** The first-collision floor in the build is intrinsic to a table that must
   learn its own seed logarithm (the same 0.886 rho pays once). What is a design choice is paying for
   it and then, separately, for a probing walk: the table-then-probe split costs about
   0.886 + 0.5 = 1.4 (c1) or 1.33 + 0.4 = 1.7 (c2) where a single walk that carries the target and
   stops at its second independent row costs 1.329 whatever the split. That is the `tw=1` arm
   (`wwalk:tw=1`, "target in the walk"). It was measured at k = 28 and 32 on Curve25519-family
   miniatures at 1.37 to 1.40 times rho-neg, 0.86 to 0.91 times the table-then-probe F = 1 arm
   (`../curve25519_tw_scaling_20261108/README.md`); it has not run on this ladder at 44 or 48 bits.
   [pcc:unverified] (those figures quoted from that README, not recomputed here).
   The table size x and jump count are not the lever: at x = 0.6 versus 0.9 the totals are equal
   within se (1.74 vs 1.76 at 48; 1.88 vs 1.85 at 44).

So the 1.7x is two stacked birthday waits (table collisions, then a probe) over rho's single
collision wait. Rho's own steps sit above its floor (0.94 to 1.07 against 0.886), which shrinks the
distance by 0.05 to 0.18 sqrt(r) relative to the floor ratios 1.6 (c1) and 1.9 (c2).
[pcc:unverified]

## Preregistered next experiment (not run)

**Question.** Does merging the two waits (target-in-walk) remove the table-then-probe excess at
44 and 48 bits on this ladder?

**One change.** Replace the oracle of `wwalk-c2` by the target-in-walk oracle; nothing else.

**Spec** (new session on the frozen 44- and 48-bit curves and target law of
`../ic_ladder_wwalk_4448_20261201/specs/`, same `target_seed`, same `order = alternate`, 1 warm-up and
2 rounds x 24 targets, L0 isolation, executor route per the task card):

| arm | role | method |
|:--|:--|:--|
| `rho-neg` | reference | `rho.negation` |
| `wwalk-c2` | baseline | `prime-projected-abscissa:size=2,scan_cap=32`, `wwalk:x=0.9,g=1,grow=2,seed=run` |
| `wwalk-c1` | baseline | as in the ladder spec |
| `wwalk-tw1` | candidate | `prime-projected-abscissa:size=1,scan_cap=32`, `wwalk:x=1.5,g=1,grow=2,tw=1,cj=1,jumps=16,seed=run`, `targets=stride-generator` (the arm of the Curve25519 study) |
| `wwalk-tw1-aa` | control | identical to `wwalk-tw1` (A/A ratio must be exactly 1) |

Seed panel and streams are frozen before execution per `docs/experiment-seeds.md`; failures are kept.

**Prediction** (w = 0, paired by target and round, 4,000 resamples, as the ladder's `evaluate.mjs`):
- S(tw1) lies in [1.33, 1.50] at 44 and at 48 bits (second-collision floor 1.329 plus up to 13 %,
  the overhead seen at k = 32).
- S(tw1) / S(wwalk-c2) <= 0.85 at both sizes, upper 95 % bound < 1.0.
- S(tw1) / S(rho-neg) <= 1.60 at both sizes (the floor ratio is 1.5).
- Walk steps beyond the build threshold: the `oracle_setup` + `relations` split is replaced by one
  walk, and its mean step count / sqrt(r) is <= 1.50.

**Kill criterion.** Any of: paired S(tw1)/S(wwalk-c2) upper 95 % bound >= 1.0 at either size; mean
S(tw1) > 1.60 at either size; any run not `verified`; the A/A ratio differs from 1; the arm refused
at plan time (then the cell is reported as refused, not re-run). A kill leaves the table-build
explanation of item 3 unconfirmed and moves the suspicion to the cost of the target-in-walk jump
construction (`cj=1` set-up charged per run).

The ratio to rho is reported as a distance, not a pass or fail; success in the owner's sense is a
verified reduction of that distance. This experiment is not authorised to run by this document.
