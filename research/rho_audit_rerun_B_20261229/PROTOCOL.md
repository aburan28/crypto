# Plan B rerun: genus-3 IC vs a negation rho with the fast group law

Frozen protocol. Study directory `research/rho_audit_rerun_B_20261229`.
Executes `research/rho_reference_audit_20261121/AUDIT.md` (revision 5),
"Step 5. Plan B: rows 5 and 4 (g = 3 cell), genus-3 IC vs a negation rho with
the fast group law". Written before any measurement; no line of this file or
of `seeds.json` is edited after `FROZEN.sha256` exists. Any later change goes
in a dated `ADDENDUM.md` with its reason.

## 0. Question and standing of the row

Leaderboard rows 5 and 4 (g = 3 cell) rest on
`research/genus_ladder_scale_20261115/RESULTS.md` L34-38: 2LP+pre / rho in
FPM_mid is 0.591 [0.437, 0.870] at p = 8209, 0.741 [0.492, 1.42] at 16411 and
0.537 [0.407, 0.686] at 32771. The rho reference there is priced at Cantor,
219-227 F_p multiplications per step, and its 6 runs per prime carry a
coefficient of variation of 0.34 / 0.61 / 0.31 (AUDIT.md Step 5, Plan B,
"Cost"), so most of that interval is rho's own walk-length noise.

Audit revision 5 records rows 4 and 5 as **unranked across the §5a GAE band**
and therefore NOT-A-CLAIM in GAE terms. **This study is an FPM-band reading
only.** Nothing here can rank the row in the GAE band, and no sentence of
`RESULTS.md` will claim it does. The verdict reported is the audit's verdict
for the FPM-band reading (AUDIT.md revision 5: "row 5 is AT-RISK in the FPM
band only").

Two things make rho honestly stronger without changing the walk:

1. **The fast group law.** `src/cryptanalysis/genus_ladder_fastgroup.rs`
   (`FastJ`) computes `JCurve::cantor`'s result at genus 3 for about 97 F_p
   multiplications and 1 inversion per addition against Cantor's 219 and 5
   (`research/hecdlp_fastgroup_20261116/NOTES.md`, smoke table). It was never
   wired into the rho driver (NOTES L49).
2. **Pricing rho at its ideal step count** `s* = sqrt(pi r / 4)` instead of at
   the lucky or unlucky step count six runs happened to take. AUDIT.md
   revision 5 records that the `scale_g3` rho runs average 1.2-1.44x the ideal
   step count, so the recorded ratios flatter the IC.

## 1. Claims and predictions

Each is scored done / partial / not attempted against the frozen rule.

| id | claim | prediction (frozen) |
|:--|:--|:--|
| P1 | The `--group-law fast` switch is an identity on the measurement: over the identity-control panel, `steps`, `walk_ops`, `group_ops`, `native`, `recovered` and `certified` of the rho arm, and `trials`, `relations`, `la_mul`, `group_ops` and `recovered` of the IC arm, are equal element for element with and without the flag | exact equality in every cell |
| P2 | Under the fast law every group operation is tallied: `fast_ops + fallback_ops + trivial_ops = group_ops` | exact equality |
| P3 | The Cantor fallback is rare at these primes | `fallback_ops / group_ops < 0.01` at every prime |
| P4 | The fast law is cheaper per group operation in FPM_mid | FPM_mid per group op, Cantor / fast, in [2.1, 2.6] at g = 3 |
| P5 | **Step 1, reading (a)** — exact repricing of rho at `s*` with Cantor in both arms, FPM_mid, p = 32771 | point ratio 2LP/rho in [0.60, 0.80] (0.537 x 1.2-1.44) |
| P6 | **Step 1, reading (c)** — exact repricing with the fast law in both arms, FPM_mid, p = 32771 | point ratio in [1.3, 1.5] (AUDIT.md revision 5) |
| P7 | **Step 2** — measured rho under the fast law: mean steps / `s*` | in [1.0, 1.5] at every prime |
| P8 | **Step 2-3** — measured 2LP/rho, fast law in both arms, FPM_mid, p = 32771 | 95% interval overlaps the step-1 reading (c) point ratio |
| P9 | Verdict for the row in AUDIT.md's terms | the audit expects REVERSED or UNRESOLVED; it is not predicted which |

## 2. Arms

All arms run the same binary, built once from the same working tree, sha256
recorded in `FROZEN.sha256` and `binaries.sha256`.

| arm | command arm letter | group law |
|:--|:--|:--|
| `R_cantor` | `--arms R` | `--group-law cantor` (the frozen instrument) |
| `R_fast` | `--arms R` | `--group-law fast` |
| `C_cantor` | `--arms c` (2LP + prefilter) | `--group-law cantor` |
| `C_fast` | `--arms c` | `--group-law fast` |

`--cc 2.0 --max-h 8 --genera 3`, as in `scale_g3`. The SGE arm of AUDIT.md's
step 3 is **dropped** (see §7).

## 3. Instances

The frozen instances of `research/genus_ladder_scale_20261115/scale_g3.jsonl`,
pinned by curve seed so no instance search runs and the panel is identical to
the recorded one:

```
--curve-seeds 8209=6/18/23,16411=8/27/43,32771=8/16/31
```

| p | curve seeds | r (from scale_g3.jsonl) |
|--:|:--|:--|
| 8209 | 6, 18, 23 | 79318712989, 282865503499, 551414095951 |
| 16411 | 8, 27, 43 | 549875636117, 1109343192739, 558186726197 |
| 32771 | 8, 16, 31 | 8851867655291, 17613478574387, (curve seed 31) |

The run is admitted only if the binary re-derives the same `r` for every
(p, curve seed); a mismatch stops the study and is recorded as a failure.

## 4. Seeds

`seeds.json`, policy `isogeny-labs/experiment-seeds/v1`. Target seeds are the
`genus_ladder` `--seeds N` panel, i.e. the integers `1..=N`, which is what
`scale_g3` used (`seeds: 2`). The A/B arm is **not** in any stream key: the
Cantor and fast arms of one (p, curve seed, target seed) run the identical
instance and the identical walk. Details and the full mapping are in
`seeds.json`.

## 5. Controls

| id | control | what it rules out |
|:--|:--|:--|
| IC1 | **Identity control**: `R_cantor` vs `R_fast` and `C_cantor` vs `C_fast` on the same (p, curve seed, target seed), compared field by field as in P1 | that the law swap changed the measurement rather than its price |
| IC2 | **Unit test** `group_law_fast_is_an_identity_on_steps_and_answers_g3` in `src/cryptanalysis/genus_ladder.rs`, plus `group_law_fast_is_a_no_op_at_genus_2`, run with `cargo test --release` and the output retained | the same, in-crate, at a third prime (p = 1031) |
| IC3 | **Tally closure** (P2) and fallback rate (P3) | untallied or mispriced field work on the fast path |
| AA1 | **A/A**: `R_fast` is run as two labelled replicate blocks over disjoint target-seed halves of the same panel; the two block means give the noise floor against which an A/B difference is read | reading a difference smaller than the instrument's own spread |
| AA2 | The recorded `scale_g3` rho runs (seeds 1-2) are re-run as `R_cantor` in this study; their counted fields must reproduce the recorded ones exactly | that the working tree changed the Cantor instrument |
| NEG | **Negative control**: `--group-law fast` at genus 2, where `FastJ` is unsupported, must be the Cantor run count for count and must report `group_law = cantor` (unit test `group_law_fast_is_a_no_op_at_genus_2`) | a flag that silently changes something it should not |

## 6. Phases

**Phase 0 (controls, before data).** `cargo test --release` for IC2/NEG; then
IC1 on the full identity panel at p = 8209 and 16411 (3 curves x 2 seeds,
both laws, both arms). Retained as `phase0_*.jsonl` / `phase0_test.log`.

**Phase 1 (step 1: exact repricing).** No new walk. `reprice.py` reads
`research/genus_ladder_scale_20261115/scale_g3.jsonl` (the frozen recorded
runs) and the per-group-operation field costs measured in phase 0, and
reprices rho at its ideal step count:

- ideal steps `s* = sqrt(pi * r / 4)` per instance;
- ideal rho group operations
  `G* = s* * mean(walk_ops / steps) + mean(group_ops - walk_ops)`,
  both means taken over that prime's recorded `R_rho_neg` runs (this carries
  the walk's own setup and cycle-check overhead across unchanged);
- per-group-operation field work `(m_L, i_L)` for law `L`:
  Cantor from the recorded runs (`cantor_mul / group_ops`,
  `cantor_inv / group_ops`), fast from phase 0's `R_fast` runs
  (`cantor_mul / group_ops`, `cantor_inv / group_ops`, which under the fast
  law already hold fast path plus fallback);
- `FPM_x(rho, L) = G* * (m_L + I_x * i_L)` for `x` in
  {low: I = 1, mid: I = 10, high: I = 30} (`src/bin/genus_ladder_analyze.rs`
  L13-16; `la_mul = 0` for rho, so kappa does not enter);
- `FPM_x(IC, Cantor)` from the recorded `C_double_lp+pre` runs, unchanged:
  `cantor_mul + rel_mul + I_x * cantor_inv + kappa_x * la_mul`;
- `FPM_x(IC, fast)` replaces that run's group-law cost by the fast price at
  the same group-operation count:
  `group_ops * (m_fast + I_x * i_fast) + rel_mul + kappa_x * la_mul`.

Three readings per prime and per band point:
(a) Cantor rho at `s*` vs Cantor IC; (b) fast rho at `s*` vs Cantor IC;
(c) fast rho at `s*` vs fast IC.

**Phase 2 (step 2: measured rho under the fast law).** `R_fast` and
`R_cantor` on the pinned instances with the frozen seed panel of
`seeds.json`, at p = 8209, 16411, 32771.

**Phase 3 (step 3: IC arms under the fast law).** `C_fast` and `C_cantor` on
the pinned instances with the frozen IC seed panel of `seeds.json`.

Phases 2 and 3 run under `python3 tools/benchrec.py run
benchmarks/records/20261127T0609Z-rho-audit-rerun-genus3-fastlaw-row5.json
research/rho_audit_rerun_B_20261229/launch.sh`.

## 7. Panel, and the cells dropped for the time budget

The whole measurement phase is capped at about 90 minutes on a shared 4-vCPU
host, at most 2 threads, `taskset -c 2,3`. AUDIT.md's step 2 asks for
`--seeds 80` (240 rho runs per prime) and its step 3 for 12 IC runs per prime
with and without SGE. That does not fit. **Frozen smaller panel, decided
before any run:**

| phase | frozen here | AUDIT.md asked for | why dropped |
|:--|:--|:--|:--|
| 2 (rho) | `--seeds 20` (60 runs per prime per law), both laws | `--seeds 80`, fast only + a subset at Cantor | 60 runs per prime give a 95% half-width of about +-8% at CV 0.31 and about +-15% at CV 0.61, enough for P7/P8 but not to separate 1.07 from 1; step 1 is the decisive reading and is unaffected |
| 3 (IC) | `--seeds 4` (12 runs per prime per law), no SGE | `--seeds 4` with and without `--sge 4,3` | the SGE composition is a different lever (`genus_ladder_sge_20261115`), not part of the row's verdict; it would roughly double phase 3 |
| 2-3 | p in {8209, 16411, 32771} | the same | - |

**Wall-clock cap.** `launch.sh` runs the phases in the order 2 (8209, 16411,
32771) then 3 (8209, 16411, 32771) and stops launching new cells once 75
minutes of measurement have elapsed. Every cell that ran is retained; every
cell not launched is listed in `RESULTS.md` as not attempted, with the reason.
A partially completed phase is analysed over the cells that completed, and
`RESULTS.md` says so.

## 8. Analysis (frozen)

- Primary metric: **counted** FPM (low / mid / high), FPM_mid primary. Wall
  times are secondary, unverified, and reported only as a footnote: the host
  is shared with another agent.
- Uncertainty: the hierarchical bootstrap of `src/bin/genus_ladder_analyze.rs`
  (resample curves with replacement, then runs within a curve, 2000
  resamples, percentile 2.5 / 97.5), reimplemented in `analyze.py` and
  checked against the recorded `g3_analysis.json` cells it can reproduce.
- For step 1 the rho side is deterministic at `s*`, so the interval of the
  ratio comes from the IC runs alone, as AUDIT.md's Plan B specifies.
- For steps 2-3 the ratio is cell mean IC / cell mean rho, bootstrapped
  jointly (curves resampled once, both arms read on the resampled curves).
- No cell, prime, seed or trial is dropped after seeing an outcome. Failed,
  uncertified and capped runs are retained and reported.

## 9. Decision rules (frozen, AUDIT.md's terms)

Read at **p = 32771**, FPM_mid, from step 1 reading (c) (the decisive reading)
and checked against the measured steps 2-3 ratio:

- **REVERSED** — the 95% interval of 2LP / rho with the fast law in both arms
  lies entirely **above 1**.
- **SURVIVES** — the 95% interval lies entirely **below 1**.
- **UNRESOLVED** — the interval contains 1. Reported as unresolved with the
  point ratio as the distance remaining. It is **not** counted as reversed.
- **NOT DECIDED BY BATCHING** — reserved for Plan A; recorded here only if
  the fast law turns out not to change the reading at all (fast / Cantor FPM
  per group op below 1.1), in which case the row stays AT-RISK in the FPM
  band with the remaining lever named.

If step 1 and steps 2-3 disagree on which side of 1 the interval falls, the
verdict is **UNRESOLVED** and both readings are reported.

The row's GAE-band standing is NOT-A-CLAIM before and after this study
(AUDIT.md revision 5); this verdict qualifies the FPM-band reading only.

## 10. Distance to rho

`RESULTS.md` reports, for every prime and every band point, the point ratio
2LP / rho and its interval as the distance remaining, never as a pass/fail
gate (CLAUDE.md, "Success criterion").

## 11. Knowledge base

The `research-kb` MCP server is **unavailable** in this session: `ToolSearch`
for `search_knowledge` returned no such tool, and the CLI fallback
`scripts/research-kb status` fails with "research-kb: no executable found".
No `source_id` is recorded. Sources checked are repository files, listed in
`RESULTS.md`.

## 12. Code change

`--group-law cantor|fast` in `src/bin/genus_ladder.rs`, `GroupLaw`,
`run_rho_policy_law`, `run_ic_ext_law`, `impl CountedGroup for FastJ` and the
two unit tests in `src/cryptanalysis/genus_ladder.rs`.
`src/cryptanalysis/genus_ladder_fastgroup.rs` is unmodified. The sha256 of
both changed sources, of the source commit and of the built binary are in
`FROZEN.sha256` and `binaries.sha256`.

## 13. Retention

Every jsonl line of every phase, every launcher log, the `cargo test` output
and every failure are kept in this directory. Raw data also goes to the bench
record named in the task card.
