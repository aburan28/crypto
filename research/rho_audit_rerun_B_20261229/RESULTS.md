# Plan B rerun — results: genus-3 IC against a negation rho with the fast group law

Study `research/rho_audit_rerun_B_20261229`. Executes
`research/rho_reference_audit_20261121/AUDIT.md` (revision 5), "Step 5. Plan B:
rows 5 and 4 (g = 3 cell)". Protocol and seeds frozen before any measurement in
`FROZEN.sha256` (`frozen_utc = 2026-12-29T05:39:42Z`), post-freeze changes
disclosed in `ADDENDUM.md`.

> **Repaired 2026-12-30 after an independent rejection.** Six defects were
> filed against the 2026-12-29 version of this file; all six are accepted and
> repaired, and the repairs are disclosed in `ADDENDUM.md` §§6-12. No
> measurement was rerun and no new measurement was taken: every repaired
> number is a re-analysis of the same retained raw jsonl. Three repairs change
> numbers; the changes are printed beside the old ones in §4 and summarised in
> §11. The verdict does not change.

**Verdict under the frozen rule (`PROTOCOL.md` §9 — read at p = 32771,
FPM_mid, from step-1 reading (c)): REVERSED.** The 95% interval of
2LP+pre / rho there is **1.651 [1.213, 2.450]**, entirely above 1.
[pcc:unverified]

The frozen rule reads one band point. As a **band sensitivity** outside that
rule, the same reading is above 1 at FPM_high (1.405 [1.032, 2.083]) and below
1 at FPM_low (0.458 [0.338, 0.674]) [pcc:unverified], so a reader who prices
an inversion at one multiplication keeps the row. The words REVERSED,
SURVIVES and UNRESOLVED are used in this file only for the single band point
the frozen rule reads.

> **Standing of the row is unchanged.** Audit revision 5 records rows 4 and 5 as
> **unranked across the §5a GAE band** and therefore NOT-A-CLAIM. This study is an
> **FPM-band reading only**. Nothing below ranks the row in the GAE band, and the
> verdict qualifies the FPM-band reading that audit revision 5 called
> "AT-RISK in the FPM band only".

## 1. Headline

At p = 32771, FPM_mid, with the fast group law in both arms and rho priced at its
ideal step count, 2LP+pre / rho is **1.651 [1.213, 2.450]** by the decisive step-1
repricing and **1.543 [1.147, 2.706]** measured in steps 2-3; the recorded row is
0.537 [0.407, 0.686]. [pcc:unverified] Both new intervals lie entirely above 1, so
the frozen rule of `PROTOCOL.md` §9 returns REVERSED. [pcc:unverified]

The effect is **not uniform across the FPM band**, which the frozen rule does not
read: at FPM_low (I = 1) the same reading is 0.458 [0.338, 0.674] from step 1 and
0.428 [0.320, 0.772] measured, both entirely below 1. [pcc:unverified] The honest
statement of the row is that the IC arm is behind the matched rho wherever an
inversion costs 10 or 30 multiplications and ahead of it where an inversion costs
1. [pcc:unverified]

## 2. Predictions scored

| id | prediction (frozen) | outcome | score |
|:--|:--|:--|:--|
| P1 | identity: counted fields equal with and without `--group-law fast` | 24 pairs (12 rho, 12 IC), **0 mismatches** on every listed field [pcc:unverified] | **done** |
| P2 | `fast_ops + fallback_ops + trivial_ops = group_ops` | **exact on all 12 rho pairs; short by exactly `verify_ops` (46-59 of about 45,000 ops, about 0.1%) on all 12 IC pairs** [pcc:unverified] | **failed — a mispricing, now repriced** — see §5 IC3 |
| P3 | `fallback_ops / group_ops < 0.01` | 3550 / 10528940 = **3.37e-4** overall; 1.24e-4 to 5.04e-4 per prime [pcc:unverified] | **done** |
| P4 | FPM_mid per group op, Cantor / fast, in [2.1, 2.6] | **2.512** (p = 8209), **2.513** (p = 16411), **2.513** (p = 32771, in situ) [pcc:unverified] | **done** |
| P5 | step 1 reading (a), p = 32771, point ratio in [0.60, 0.80] | **0.710** [pcc:unverified] | **done** |
| P6 | step 1 reading (c), p = 32771, point ratio in [1.3, 1.5] | **1.651** — right direction, above the predicted interval [pcc:unverified] | **partial** |
| P7 | measured fast-law rho, mean steps / s*, in [1.0, 1.5] | **1.018 / 1.039 / 1.070** at p = 8209 / 16411 / 32771 [pcc:unverified] | **done** |
| P8 | measured step 2-3 interval overlaps the step-1 (c) point ratio | at p = 32771 the measured interval [1.147, 2.706] contains the step-1 point 1.651 [pcc:unverified] | **done** |
| P9 | verdict in AUDIT.md's terms | REVERSED at the frozen reading point (p = 32771, FPM_mid); above 1 at FPM_high and below 1 at FPM_low [pcc:unverified] | **done** |

## 3. Why the recorded row moves

Two levers, each isolated, both in counted units.

**The group law.** Measured in phase 0 on the identity panel, one genus-3 group
operation costs **219.02 F_p multiplications and 5.00 inversions** under Cantor
and **97.08 multiplications and 1.00 inversions** under `FastJ`
[pcc:unverified] — 2.512x in FPM_mid. [pcc:unverified] Phase 0 ran only at
p = 8209 and 16411, so at the decision prime the fast cost is measured in situ
on this study's own 60 `phase2_R_fast_32771` runs: **97.034 multiplications and
1.000 inversions**, 2.513x in FPM_mid [pcc:unverified] (`ADDENDUM.md` §7; the
2026-12-29 version substituted the mean of the two phase-0 primes here without
saying so). This matches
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

| p | band | recorded | (a) Cantor rho at s* | (b) fast rho, Cantor IC | (c) fast law both arms | (c) as reported 2026-12-29 |
|--:|:--|--:|:--|:--|:--|:--|
| 8209 | low | 0.222 | 0.247 [0.174, 0.451] | 0.564 [0.397, 1.030] | 0.441 [0.310, 0.805] | 0.440 [0.310, 0.805] |
| 8209 | **mid** | **0.591** | 0.657 [0.465, 1.203] | 1.650 [1.168, 3.022] | **1.505 [1.064, 2.758]** | 1.505 [1.064, 2.762] |
| 8209 | high | 0.454 | 0.505 [0.357, 0.926] | 1.466 [1.037, 2.688] | 1.283 [0.907, 2.351] | 1.283 [0.907, 2.351] |
| 16411 | low | 0.272 | 0.375 [0.303, 0.429] | 0.858 [0.692, 0.980] | 0.681 [0.550, 0.777] | 0.681 [0.550, 0.777] |
| 16411 | **mid** | **0.741** | 1.022 [0.831, 1.165] | 2.569 [2.088, 2.927] | **2.362 [1.916, 2.689]** | 2.361 [1.922, 2.691] |
| 16411 | high | 0.567 | 0.782 [0.636, 0.891] | 2.272 [1.841, 2.588] | 2.011 [1.636, 2.288] | 2.011 [1.636, 2.289] |
| 32771 | low | 0.189 | 0.251 [0.185, 0.368] | 0.572 [0.423, 0.840] | 0.458 [0.338, 0.674] | 0.458 [0.338, 0.674] |
| 32771 | **mid** | **0.537** | 0.710 [0.522, 1.053] | 1.786 [1.313, 2.645] | **1.651 [1.213, 2.450]** | 1.651 [1.213, 2.447] |
| 32771 | high | 0.410 | 0.542 [0.399, 0.803] | 1.574 [1.157, 2.331] | 1.405 [1.032, 2.083] | 1.405 [1.032, 2.082] |

The last column is the 2026-12-29 reading, kept so every repaired number can be
compared with the one it replaces. [pcc:unverified] The differences are third
decimal and come from the three repairs of §11; the pre-repair analysis is
retained verbatim in `reprice_before_repair.json`. [pcc:unverified]

The `recorded` column reproduces `genus_ladder_scale_20261115/RESULTS.md` L34-38
(0.591 / 0.741 / 0.537 at FPM_mid) exactly from the recorded jsonl.
[pcc:unverified]

**Steps 2-3 — measured.** 60 rho runs and 12 IC runs per prime per law; 360 + 72
runs launched, 432 completed, **0 failures, 0 skips, 0 capped runs**.
[pcc:unverified]

| p | n(rho fast) | n(IC fast) | steps / s* | fallback rate | (a) Cantor both | (c) fast both, FPM_mid | (c) as reported 2026-12-29 | A/A noise floor |
|--:|--:|--:|--:|--:|:--|:--|:--|:--|
| 8209 | 60 | 12 | 1.018 | 5.04e-4 | 0.642 [0.463, 1.107] | 1.469 [1.056, 2.558] | 1.469 [1.053, 2.473] | 1.276 [0.966, 1.757] |
| 16411 | 60 | 12 | 1.039 | 2.39e-4 | 0.987 [0.739, 1.331] | 2.281 [1.743, 3.034] | 2.281 [1.723, 3.051] | 1.179 [0.870, 1.604] |
| 32771 | 60 | 12 | 1.070 | 1.24e-4 | 0.663 [0.494, 1.176] | 1.543 [1.147, 2.706] | 1.542 [1.144, 2.787] | 1.189 [0.851, 1.926] |

The A/A column is unchanged by the repairs: its stream key (`SEED + 7 + p`)
never contained a string and was reproducible already. [pcc:unverified]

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
- **IC3 (tally closure, P2) — fails, and it is a mispricing.** The rho arm closes
  exactly on all 12 pairs. [pcc:unverified] The IC arm is short by 46-59 group
  operations out of about 45,000 (about 0.1%) [pcc:unverified], and the shortfall
  equals `verify_ops` **exactly** on all 12 pairs (46, 46, 52, 52, 59, 59, 58, 58,
  58, 58, 52, 52). [pcc:unverified] **Diagnosed:** the `certify` closure of
  `src/cryptanalysis/genus_ladder.rs` (near L2293) calls
  `curve.mul(ops, inst.g, t)` directly instead of the law-routed group operation,
  so those operations never reach `FastJ`. They are therefore missing from its
  tally (the closure gap) *and* their Cantor field work is missing from
  `fast_field_work(fj)`, which is all `res.cantor_mul` holds under the fast law,
  while the Cantor arm counts the same work in `curve.fmul() - fm0`. The two arms
  were priced **asymmetrically**: this is a mispricing, not a reporting omission.
  Both analyses now price `verify_ops` at the Cantor per-group-operation cost in
  both arms (`ADDENDUM.md` §8). The correction *raises* the IC side, i.e. moves
  towards the reversal: measured reading (c) at FPM_mid 1.4691 -> 1.4694 (8209),
  2.2808 -> 2.2810 (16411), 1.5425 -> 1.5425 (32771), and step-1 (c) at
  p = 32771 1.6513 -> 1.6514 [pcc:unverified] — 0.003-0.02% of IC FPM, no verdict
  moved. The closure check still does not close, because the instrument emits no
  counter for these operations; `IcResult` has no `trivial_ops` field at all
  (`fast_ops` L1553, `fallback_ops` L1556) and the IC arm never emits that key, so
  the 0 in the check comes from `identity_check.py`'s `b.get('trivial_ops', 0)`.
  **Correct follow-up:** route `certify` through the same `CountedGroup` the walk
  uses, or emit its field work as its own counter. The one-line `trivial_ops`
  assignment named in the 2026-12-29 version of this file and in `ADDENDUM.md` §4
  would have fixed nothing; that diagnosis is withdrawn.
- **AA1 (A/A).** The fast-law rho panel read as two labelled replicate blocks over
  disjoint target-seed halves gives 1.276 [0.966, 1.757], 1.179 [0.870, 1.604] and
  1.189 [0.851, 1.926]. [pcc:unverified] Every interval contains 1, so the
  instrument shows no block effect — but the floor is wide. **The measured step 2-3
  effect at p = 32771 (1.543) is inside that A/A band**, so the measured arm alone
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
[pcc:unverified] At FPM_high it is 1.41x behind. [pcc:unverified] The gap moves
with p across the three primes non-monotonically (1.505, 2.362, 1.651 at FPM_mid)
[pcc:unverified], so no exponent is claimed from three points.

## 7. Panel actually run, and what was dropped

The frozen smaller panel of PROTOCOL.md §7 ran **in full**: phases 2 and 3 took 13
minutes of the 75-minute cap, and `not_attempted.txt` was never written.
[pcc:unverified] Against AUDIT.md's request, the frozen panel had already dropped
`--seeds 80` in favour of `--seeds 20` (60 rho runs per prime per law) and the
`--sge 4,3` composition in phase 3; both were frozen before any run, with the
reasons in PROTOCOL.md §7.

A **third** deviation was not in that table and is disclosed here: AUDIT.md step 5,
Plan B, command 3 (L474) asks for `--arms ac`; this study ran `--arms c` only, as
`PROTOCOL.md` §2 and `seeds.json` (`phases.phase3_ic.arms`) record. The `a` arm is
the single-large-prime index calculus, not the 2LP+prefilter arm the row is about,
so dropping it costs the row nothing — but it was a deviation from AUDIT.md and
`PROTOCOL.md` §7 did not list it (`ADDENDUM.md` §10).

## 8. Threats to the reading

1. **The reading is band-point dependent.** The frozen rule reads FPM_mid and
   returns REVERSED; the same reading is above 1 at FPM_high (1.405) and below 1
   at FPM_low (0.458). [pcc:unverified] A reader who prices an inversion at one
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
5. The IC arm's tally does not close (§5 IC3), and the cause is an asymmetric
   price, not a bookkeeping gap: the verification group operations are Cantor work
   that the fast arm dropped and the Cantor arm kept. Both arms are now priced
   alike; the correction is 0.003-0.02% of IC FPM and moves the ratio up, towards
   the reversal, not away from it. [pcc:unverified] What remains is that the
   instrument emits no counter for these operations, so the closure identity
   cannot be checked from the jsonl alone.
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
| `identity_control.json`, `reprice.json`, `analysis.json` | the three analyses (repaired 2026-12-30) |
| `reprice_before_repair.json`, `analysis_before_repair.json` | the 2026-12-29 analyses, retained unmodified |
| `launch.log`, `phase0_test.log` | launcher and unit-test output |
| `figure.svg`, `figure.png`, `REPORT.typ`, `REPORT.pdf` | report |

## 11. Repairs of 2026-12-30, and what each changed

An independent verifier rejected the 2026-12-29 version of this study and filed
six defects. All six are accepted; none is disputed. Each repair is a
re-analysis of the same retained raw jsonl — **no cell was rerun, no cell was
added, no cell was dropped, and no raw datum was touched.** Full text and
reasons: `ADDENDUM.md` §§6-12.

| # | defect | status | what it changed |
|:--|:--|:--|:--|
| 1 | bootstrap streams keyed with Python's salted builtin `hash()` on string tuples, so no interval was reproducible | fixed: stream key is now SHA-256 of the cell label over the manifest's seed 20261229 | every 95% interval endpoint, in the third decimal; `reprice.json` and `analysis.json` are now byte-identical across `PYTHONHASHSEED=1` and `2` [pcc:unverified] |
| 2 | IC3 / P2 closure gap misdiagnosed as a reporting omission | fixed: it is a mispricing (`certify` bypasses the routed law); both arms now price `verify_ops` at Cantor | measured (c) FPM_mid 1.4691 -> 1.4694, 2.2808 -> 2.2810, 1.5425 -> 1.5425; step-1 (c) at 32771 1.6513 -> 1.6514 [pcc:unverified] |
| 3 | fast-law cost at the decision prime p = 32771 substituted from the phase-0 mean, undisclosed | fixed: measured in situ on this study's 60 `phase2_R_fast_32771` runs (97.034 M, 1.0004 I) | step-1 (c) at 32771: FPM_mid 1.6507 -> 1.6513, FPM_low 0.4580 -> 0.4581, FPM_high 1.4046 -> 1.4052 [pcc:unverified] |
| 4 | bench-record `commit` does not resolve and `branch` is stale | disclosed, not rewritten | no number; provenance of this study is `FROZEN.sha256` and `binaries.sha256` |
| 5 | `--arms ac` asked for, `--arms c` run, not in the deviations table | disclosed in §7 | no number |
| 6 | the frozen decision word SURVIVES used at a band point the frozen rule does not read | reworded headline | no number |

**Verdict after the repairs, stated again under the frozen rule
(`PROTOCOL.md` §9 — p = 32771, FPM_mid, step-1 reading (c), checked against
steps 2-3): REVERSED.** Step 1 gives 1.651 [1.213, 2.450] and the measured
check gives 1.543 [1.147, 2.706]; both lie entirely above 1 and both agree on
the side of 1, so §9's disagreement clause does not fire. [pcc:unverified] The
verdict is unchanged from 2026-12-29. Outside the frozen rule, the same
reading is above 1 at FPM_high and below 1 at FPM_low. [pcc:unverified]

**Bench-record provenance.** The raw data of phases 2-3 lands in
`benchmarks/records/20261127T0609Z-rho-audit-rerun-genus3-fastlaw-row5.json`.
That record's `commit` field, `c1062429d088100ccec13c87fd8818636f1af822`, is
not an object in this repository, and its `branch` field names
`claude/rho-audit-reruns-20261127`, not the working branch
`claude/rho-audit-reruns-20261229`. Both were written at the record's creation
(`created_utc = 2026-11-27T06:09:39Z`), before this study existed; they are
stale and are **not** evidence about this run, and they have deliberately not
been back-edited. This study's provenance is `FROZEN.sha256`
(`source_commit = 033373af500b58c6e9df5af56b914defc445177e`, branch
`claude/rho-audit-reruns-20261229`, dirty tree with per-file sha256) and
`binaries.sha256`. [pcc:unverified]
