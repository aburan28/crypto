# Plan B rerun — results: genus-3 IC against a negation rho with the fast group law

Study `research/rho_audit_rerun_B_20261229`. Executes
`research/rho_reference_audit_20261121/AUDIT.md` (revision 5), "Step 5. Plan B:
rows 5 and 4 (g = 3 cell)". Protocol and seeds frozen before any measurement in
`FROZEN.sha256` (`frozen_utc = 2026-12-29T05:39:42Z`), post-freeze changes
disclosed in `ADDENDUM.md`.

**Verdict: REVERSED at FPM_mid (the frozen reading point), and at FPM_high; the
row SURVIVES at FPM_low.** [pcc:unverified]

> **Standing of the row is unchanged.** Audit revision 5 records rows 4 and 5 as
> **unranked across the §5a GAE band** and therefore NOT-A-CLAIM. This study is an
> **FPM-band reading only**. Nothing below ranks the row in the GAE band, and the
> verdict qualifies the FPM-band reading that audit revision 5 called
> "AT-RISK in the FPM band only".

## 1. Headline

At p = 32771, FPM_mid, with the fast group law in both arms and rho priced at its
ideal step count, 2LP+pre / rho is **1.651 [1.213, 2.447]** by the decisive step-1
repricing and **1.542 [1.144, 2.787]** measured in steps 2-3; the recorded row is
0.537 [0.407, 0.686]. [pcc:unverified] Both new intervals lie entirely above 1, so
the frozen rule of PROTOCOL.md §9 returns REVERSED at this band point.
[pcc:unverified]

The reversal is **not uniform across the FPM band**: at FPM_low (I = 1) the same
reading is 0.458 [0.338, 0.674] from step 1 and 0.428 [0.318, 0.766] measured,
both entirely below 1. [pcc:unverified] The frozen decision rule reads at FPM_mid,
so the verdict is REVERSED, but the honest statement of the row is that it is
reversed wherever an inversion costs 10 or 30 multiplications and survives where
an inversion costs 1. [pcc:unverified]

## 2. Predictions scored

| id | prediction (frozen) | outcome | score |
|:--|:--|:--|:--|
| P1 | identity: counted fields equal with and without `--group-law fast` | 24 pairs (12 rho, 12 IC), **0 mismatches** on every listed field [pcc:unverified] | **done** |
| P2 | `fast_ops + fallback_ops + trivial_ops = group_ops` | **exact on all 12 rho pairs; short by 46-59 of about 45,000 ops (about 0.1%) on all 12 IC pairs** [pcc:unverified] | **failed (reporting only)** — see §5 |
| P3 | `fallback_ops / group_ops < 0.01` | 3550 / 10528940 = **3.37e-4** overall; 1.24e-4 to 5.04e-4 per prime [pcc:unverified] | **done** |
| P4 | FPM_mid per group op, Cantor / fast, in [2.1, 2.6] | **2.512** (p = 8209), **2.513** (p = 16411) [pcc:unverified] | **done** |
| P5 | step 1 reading (a), p = 32771, point ratio in [0.60, 0.80] | **0.710** [pcc:unverified] | **done** |
| P6 | step 1 reading (c), p = 32771, point ratio in [1.3, 1.5] | **1.651** — right direction, above the predicted interval [pcc:unverified] | **partial** |
| P7 | measured fast-law rho, mean steps / s*, in [1.0, 1.5] | **1.018 / 1.039 / 1.070** at p = 8209 / 16411 / 32771 [pcc:unverified] | **done** |
| P8 | measured step 2-3 interval overlaps the step-1 (c) point ratio | at p = 32771 the measured interval [1.144, 2.787] contains the step-1 point 1.651 [pcc:unverified] | **done** |
| P9 | verdict in AUDIT.md's terms | REVERSED at FPM_mid and FPM_high, SURVIVES at FPM_low [pcc:unverified] | **done** |

## 3. Why the recorded row moves

Two levers, each isolated, both in counted units.

**The group law.** Measured in phase 0 on the identity panel, one genus-3 group
operation costs **219.02 F_p multiplications and 5.00 inversions** under Cantor
and **97.08 multiplications and 1.00 inversions** under `FastJ`
[pcc:unverified] — 2.512x in FPM_mid. [pcc:unverified] This matches
`research/hecdlp_fastgroup_20261116/NOTES.md`'s smoke figure of about 97
multiplications and 1 inversion. [pcc:unverified] Because rho is almost pure group
work and the 2LP arm spends about three quarters of its FPM on linear algebra
(`genus_ladder_scale_20261115/RESULTS.md`: LA share 0.75-0.77 [pcc:unverified]),
the same cheaper law helps rho far more than it helps the IC arm.

**The step count.** The six recorded `scale_g3` rho runs took **1.112 / 1.380 /
1.323** times the ideal `s* = sqrt(pi r / 4)` at p = 8209 / 16411 / 32771
[pcc:unverified], so the recorded reference was an unlucky rho. Repricing at `s*`
with Cantor on both sides alone moves p = 32771 from 0.537 to **0.710**
[pcc:unverified] and p = 16411 from 0.741 to **1.022** [pcc:unverified], i.e. a
third of the recorded margin was rho's own walk-length noise. [pcc:unverified]
Measured under the fast law the walk lands at 1.018-1.070 of `s*`
[pcc:unverified], confirming that `s*` is the right reference and not an
unreachable lower bound.

## 4. Per-cell table

**Step 1 — exact repricing (no new walk; rho deterministic at `s*`, so the
interval comes from the IC runs only).** 2LP+pre / rho, point [95%].
[pcc:unverified]

| p | band | recorded | (a) Cantor rho at s* | (b) fast rho, Cantor IC | (c) fast law both arms |
|--:|:--|--:|:--|:--|:--|
| 8209 | low | 0.222 | 0.247 [0.174, 0.451] | 0.564 [0.397, 1.034] | 0.440 [0.310, 0.805] |
| 8209 | **mid** | **0.591** | 0.657 [0.465, 1.203] | 1.650 [1.168, 3.028] | **1.505 [1.064, 2.762]** |
| 8209 | high | 0.454 | 0.505 [0.357, 0.926] | 1.465 [1.037, 2.688] | 1.283 [0.907, 2.351] |
| 16411 | low | 0.272 | 0.375 [0.303, 0.429] | 0.858 [0.692, 0.979] | 0.681 [0.550, 0.777] |
| 16411 | **mid** | **0.741** | 1.022 [0.829, 1.165] | 2.569 [2.083, 2.927] | **2.361 [1.922, 2.691]** |
| 16411 | high | 0.567 | 0.782 [0.634, 0.891] | 2.272 [1.845, 2.588] | 2.011 [1.636, 2.289] |
| 32771 | low | 0.189 | 0.250 [0.185, 0.368] | 0.572 [0.422, 0.842] | 0.458 [0.338, 0.674] |
| 32771 | **mid** | **0.537** | 0.710 [0.522, 1.052] | 1.785 [1.312, 2.645] | **1.651 [1.213, 2.447]** |
| 32771 | high | 0.410 | 0.542 [0.398, 0.803] | 1.573 [1.157, 2.330] | 1.405 [1.032, 2.082] |

The `recorded` column reproduces `genus_ladder_scale_20261115/RESULTS.md` L34-38
(0.591 / 0.741 / 0.537 at FPM_mid) exactly from the recorded jsonl.
[pcc:unverified]

**Steps 2-3 — measured.** 60 rho runs and 12 IC runs per prime per law; 360 + 72
runs launched, 432 completed, **0 failures, 0 skips, 0 capped runs**.
[pcc:unverified]

| p | n(rho fast) | n(IC fast) | steps / s* | fallback rate | (a) Cantor both | (c) fast both, FPM_mid | A/A noise floor |
|--:|--:|--:|--:|--:|:--|:--|:--|
| 8209 | 60 | 12 | 1.018 | 5.04e-4 | 0.642 [0.465, 1.093] | 1.469 [1.053, 2.473] | 1.276 [0.966, 1.757] |
| 16411 | 60 | 12 | 1.039 | 2.39e-4 | 0.987 [0.755, 1.326] | 2.281 [1.723, 3.051] | 1.179 [0.870, 1.604] |
| 32771 | 60 | 12 | 1.070 | 1.24e-4 | 0.663 [0.493, 1.162] | 1.542 [1.144, 2.787] | 1.189 [0.851, 1.926] |

## 5. Controls

- **IC1 (identity).** 12 rho pairs and 12 IC pairs on (p, curve seed, target seed)
  at p = 8209 and 16411. Every field of PROTOCOL.md's P1 list is equal element for
  element: `steps`, `walk_ops`, `group_ops`, `native`, `ok`, `certified` and the
  uncharged counters on the rho side; `trials`, `relations`, `candidates`,
  `group_ops`, `la_mul`, `la_add`, `rel_mul`, `core_rows`, `core_cols`, `splits`,
  `fb_cols`, `setup_ops`, `ok`, `certified` on the IC side. **0 mismatches.**
  [pcc:unverified] The flag changes the price of the measurement and nothing else.
- **IC2 / NEG (unit tests): NOT OBTAINED — blocked by the host.**
  `group_law_fast_is_an_identity_on_steps_and_answers_g3` and
  `group_law_fast_is_a_no_op_at_genus_2` are present in the source
  (`src/cryptanalysis/genus_ladder.rs`) but **were never executed**: on three
  attempts the kernel killed `rustc` for lack of memory while compiling the
  `crypto` lib-test crate on this shared container. The retained
  `phase0_test.log` shows `error: could not compile crypto (lib test)` with
  **zero `error[Exxxx]` diagnostics** [pcc:unverified], i.e. an out-of-memory
  kill, not a compilation failure — but this study offers **no evidence that
  these two tests pass**, and none should be read into it. See `ADDENDUM.md` §3.
  The in-run identity control IC1 is the stronger and independent evidence for
  the same property, and it did run, before phases 1-3. The genus-2 negative
  control NEG is **not covered** by IC1 and is therefore simply missing from
  this study.
- **IC3 (tally closure, P2).** The rho arm closes exactly on all 12 pairs.
  [pcc:unverified] The IC arm is short by 46-59 group operations out of about
  45,000 (about 0.1%). [pcc:unverified] **Diagnosed:** in
  `src/cryptanalysis/genus_ladder.rs` the IC path copies only
  `(res.fast_ops, res.fallback_ops) = (t.fast_ops, t.fallback_ops)` and never
  copies `t.trivial_ops`, where the rho path copies all three; the emitted IC rows
  therefore always carry `trivial_ops = 0` and the closure check is short by
  exactly the trivial count. This is a **reporting omission, not a mispricing**:
  `fast_field_work` sums `fast_mul + fallback_mul` and `fast_inv + fallback_inv`
  only, so operations on the trivial path contribute no field work and no FPM. The
  fix is one assignment and is named as a follow-up; the binary was not changed
  mid-study.
- **AA1 (A/A).** The fast-law rho panel read as two labelled replicate blocks over
  disjoint target-seed halves gives 1.276 [0.966, 1.757], 1.179 [0.870, 1.604] and
  1.189 [0.851, 1.926]. [pcc:unverified] Every interval contains 1, so the
  instrument shows no block effect — but the floor is wide. **The measured step 2-3
  effect at p = 32771 (1.542) is inside that A/A band**, so the measured arm alone
  does not separate the effect from rho's walk noise. [pcc:unverified] This is
  exactly why Plan B makes step 1 the decisive reading: pricing rho at `s*` removes
  the walk noise and leaves only the IC runs' spread.
- **AA2 (reproduction).** The 18 (p, curve seed, target seed) cells this study
  shares with `genus_ladder_scale_20261115/scale_g3.jsonl` reproduce the recorded
  `R_rho_neg` runs with **0 mismatches** on `steps`, `group_ops`, `walk_ops`,
  `cantor_mul`, `cantor_inv`, `native` and `certified`. [pcc:unverified] The
  working tree has not changed the Cantor instrument.

## 6. Distance to rho

Reported as distance remaining, not as a gate. At p = 32771 under the fast law in
both arms the IC arm costs **1.65x** (step 1) or **1.54x** (measured) the matched
rho at FPM_mid [pcc:unverified]: the IC arm must become about **1.6x cheaper** to
draw level there. At FPM_low it is still **0.46x** of rho, i.e. about 2.2x ahead.
[pcc:unverified] At FPM_high it is 1.41x behind. [pcc:unverified] The gap widens
with p across the three primes only non-monotonically (1.505, 2.361, 1.651 at
FPM_mid) [pcc:unverified], so no exponent is claimed from three points.

## 7. Panel actually run, and what was dropped

The frozen smaller panel of PROTOCOL.md §7 ran **in full**: phases 2 and 3 took 13
minutes of the 75-minute cap, and `not_attempted.txt` was never written.
[pcc:unverified] Against AUDIT.md's request, the frozen panel had already dropped
`--seeds 80` in favour of `--seeds 20` (60 rho runs per prime per law) and the
`--sge 4,3` composition in phase 3; both were frozen before any run, with the
reasons in PROTOCOL.md §7.

## 8. Threats to the reading

1. **The verdict is band-point dependent.** REVERSED at FPM_mid and FPM_high,
   SURVIVES at FPM_low. [pcc:unverified] A reader who prices an inversion at one
   multiplication keeps the row.
2. **Three primes, three curves each.** No exponent and no extrapolation beyond
   p = 32771.
3. **The measured arm is inside its own A/A floor** at p = 32771 (§5 AA1); the
   decisive weight is on step 1, which is a repricing of recorded runs, not a new
   race.
4. **`s*` is a lower bound for rho**, so readings (b) and (c) are readings against
   an idealised rho. The measured fast-law walk came within 1.018-1.070 of it
   [pcc:unverified], which makes the idealisation small here but does not remove
   it.
5. The IC arm's tally does not close (§5 IC3). The omission can only *under*-count
   IC work, which biases against the reversal, so the verdict is conservative with
   respect to it.
6. **The genus-2 negative control NEG was never obtained** (§5), so this study
   does not show that the new flag is inert where `FastJ` is unsupported. The
   measured cells are all genus 3, where the flag is meant to act, and IC1
   bounds what it changed there; but the negative side is untested.
7. Wall times are **not** used anywhere in this verdict: the host is a shared
   4-vCPU container (L0) with another agent running, and every number above is in
   counted FPM.

## 9. Sources checked

`research-kb` is **unavailable** in this session: `ToolSearch` for
`search_knowledge` returns no such tool, and the CLI fallback
`scripts/research-kb status` fails with "research-kb: no executable found". No
`source_id` is recorded. Repository files read:

- `research/rho_reference_audit_20261121/AUDIT.md` (revision 5), step 5, Plan B
- `research/genus_ladder_scale_20261115/RESULTS.md` L30-40 and `scale_g3.jsonl`
- `research/hecdlp_fastgroup_20261116/NOTES.md` (fast law smoke table, L37, L49)
- `src/cryptanalysis/genus_ladder.rs`, `src/cryptanalysis/genus_ladder_fastgroup.rs`,
  `src/bin/genus_ladder.rs`, `src/bin/genus_ladder_analyze.rs` L13-16

## 10. Artifacts

| file | what |
|:--|:--|
| `PROTOCOL.md`, `seeds.json`, `FROZEN.sha256` | frozen before data |
| `ADDENDUM.md` | post-freeze changes, with reasons |
| `binaries.sha256` | sha256 of the one binary used for every measured cell |
| `phase0_*.jsonl` | identity-control panel, both arms, both laws |
| `phase2_*.jsonl`, `phase3_*.jsonl` | steps 2-3, every trial retained |
| `identity_control.json`, `reprice.json`, `analysis.json` | the three frozen analyses |
| `launch.log`, `phase0_test.log` | launcher and unit-test output |
| `figure.svg`, `figure.png`, `REPORT.typ`, `REPORT.pdf` | report |
