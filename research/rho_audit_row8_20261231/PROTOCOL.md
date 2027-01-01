# Row 8, phase 1: where a Cantor group operation spends its field work, and
# an upper bound on what a faster group law could recover at genus 6-10 [pcc:unverified]

Frozen protocol. Study directory `research/rho_audit_row8_20261231`.
Executes `research/rho_reference_audit_20261121/AUDIT.md` (revision 6), row 8,
the last AT-RISK row of the rho-reference audit. Written before any
measurement that feeds a verdict; no line of this file or of `seeds.json` is
edited after `FROZEN.sha256` exists. Any later change goes in a dated
`ADDENDUM.md` with its reason.

All numbers produced under this protocol carry `[pcc:unverified]`.

## 0. Question and standing of the row

Row 8 is `research/ic_genus2_16_speedup_20261117`, the genus-2 degree-2 base
at g = 6-10. Its rho reference is the hybrid `rhoE`: the ideal
`sqrt(pi r / 4)` negation-map step count times the executed walk's measured
cost per step on the same instance, with the step priced by **Cantor**
arithmetic (`P1/PROTOCOL.md` L40-44), under
`FPM_1 = cantor_mul + 10 cantor_inv + rel_mul + la_mul`.

AUDIT.md revision 6 **estimated** the Cantor-versus-faster-law factor at [pcc:unverified]
1.2-2.5 and never measured it. PR #29 showed an estimate is not a result in
either direction: at genus 3 the projected 2.3-2.5x was accurate (2.512x
measured, `research/rho_audit_rerun_B_20261229/RESULTS.md` §2 P4) and the row
reversed, while the projected 1.2-1.6x batching factor for the GHS-weak rows
bought nothing.

This phase does **not** write a faster group law. It asks the cheap decisive [pcc:unverified]
question: given where Cantor's field work actually goes at g = 6-10, how large
can the factor be at most, and is that enough to move any at-risk cell?

Nothing here re-ranks row 8 in the GAE band of AGENTS.md §5a. This is an
`FPM_1` reading, the convention row 8 is recorded in.

## 1. At-risk cells inherited from AUDIT.md revision 6 (frozen targets)

`E` is the recorded best-arm ratio IC / rho for the cell; `M = 1 / E` is the
factor by which the cell's reading must move for IC to reach rho.

| cell | recorded E | M |
|:--|--:|--:|
| g = 7, p = 31 | 0.214 | 4.7 |
| g = 8, p = 17 | 0.444 | 2.25 |
| g = 10, p = 11 | 0.725 | 1.38 |
| g = 6, p = 31-53 | 0.13-0.43 | 2.3-7.7 |

Recorded ROBUST and carried as controls: g = 6, p >= 101 (E 0.072, 0.024);
g = 7, p = 53 (0.064); g = 8, p = 31 (0.066).

The exact per-cell `E` used in the analysis is **recomputed from the retained
raw rows** of `research/ic_genus2_16_speedup_20261117/P1/main/*.jsonl` by
`analyze.py`, with the AUDIT.md figures above as the pre-registered check. A
disagreement larger than 0.01 absolute is reported, not silently adopted.

## 2. Instrument

- Source: this repository at the commit recorded in `FROZEN.sha256`, checked
  out into a detached worktree under the scratch directory. The repository
  working tree is not modified and nothing is committed by this phase.
- `src/cryptanalysis/genus_ladder.rs`: `JCurve::cantor`, `JCurve::reduce` and
  the `Fk` polynomial arithmetic, with two changes, both recorded as
  `instrument_row8.patch` and hashed in `FROZEN.sha256`:
  1. `MAX_GENUS` 5 -> 16 and `CAP` 24 -> `4 * MAX_GENUS + 8`, the two lines
     that `research/ic_genus2_16_speedup_20261117/P1/instrument.patch` changes
     to reach g = 6-16. No hunk of that patch touches `cantor`, `reduce` or
     `Fk`; this phase deliberately takes only those two lines, so the measured
     arithmetic is the arithmetic of the current tree.
  2. **Additive counters only.** `Fk` gains a stage tag and per-stage
     multiplication and inversion tallies, per-call tallies for `divrem` and
     `xgcd`, a split of the products of a polynomial with itself into diagonal
     and off-diagonal terms, and call counts. Every counter is written beside
     the existing `mul` / `inv` tallies; no arithmetic, branch or result
     changes. `JCurve::row8_profile` and `JCurve::row8_calls` read them.
- `src/cryptanalysis/genus_ladder_fastgroup.rs`: `FastJ`, unmodified, at
  genus 3 and 4 only (`FastJ::new` rejects every other genus). This is the
  only measured faster law that exists in the repository. [pcc:unverified]
- Harnesses: `src/bin/row8_cantor_profile.rs` and `src/bin/row8_fast_anchor.rs`,
  both written for this study, both copied into the study directory and hashed.

**Identity control IC0.** The added counters must not change the measurement.
`cargo test --release --lib cryptanalysis::genus_ladder` and
`cargo test --release --lib cryptanalysis::genus_ladder_fastgroup` are run on
the instrumented worktree and the output retained in `tests.log`. A failure
stops the study.

## 3. Grid and group-operation mix

The group-operation mix measured is the one the rho reference is priced on: an
r-adding walk of **generic additions** of the running divisor with one of 32
fixed random divisors, selected by a hash of the running divisor, which is the
shape of the executed negation-map walk (in the recorded row-8 rho runs
`walk_ops` is 98-99% of `group_ops`). Doublings are measured separately and
reported, but the bound is read on the walk mix.

| g | p |
|--:|:--|
| 6 | 31, 53, 101, 211 |
| 7 | 17, 31, 53 |
| 8 | 11, 17, 31 |
| 10 | 11, 13 |
| 3, 4 (anchor and check) | 31, 8209 |

Three curves per cell, from base curve seeds 3, 13, 64 (the first admitted
seed at or above each base). 20000 group operations per curve per mix.

## 4. Seeds

`seeds.json`, policy `isogeny-labs/experiment-seeds/v1`. The curve stream and
the divisor stream are frozen there. The Cantor arm and the FastJ arm of one
(g, p, curve seed) run the **identical** walk from the identical start divisor
and the identical table: the arm is not part of any stream key.

## 5. Controls

| id | control | what it rules out |
|:--|:--|:--|
| IC0 | the crate's own tests on the instrumented worktree (§2) | that the counters changed the arithmetic |
| IC1 | **Closure**: per cell, `compose_mul + reduce_mul + final_monic_mul + outside_mul = mul_total`, and the same for inversions | an unattributed or double-counted stage |
| IC2 | **Provenance**: the measured Cantor cost per group operation at (g, p) is compared with `cantor_mul / group_ops` and `cantor_inv / group_ops` of the retained `R_rho_neg` rows of row 8's own run, `P1/main/g<g>_p<p>_cDER.jsonl`. Agreement within 10% admits the harness as a stand-in for the recorded instrument | that this harness prices a different group operation from the one row 8 was priced with |
| IC3 | **Anchor reproduction**: the measured Cantor and FastJ cost per group operation at g = 3 is compared with the recorded 219.02 mul / 4.999 inv and 97.08 mul / 1.0017 inv of `research/rho_audit_rerun_B_20261229/reprice.json` (`per_group_op`) | a harness-specific mix that does not reproduce the one measured factor the lab has |
| IC4 | **Out-of-sample check**: the bound's one free constant is calibrated at **g = 3 only** and the bound is then predicted at **g = 4** and compared with the measured g = 4 FastJ factor | a bound fitted to the answer it is checked against |
| NEG | FastJ at genus 6-10 must refuse to construct (`FastJ::new` returns an error), recorded in `fastj_refusal.log` | a silent fallback that would make the anchor meaningless |

## 6. The bound (frozen before any measurement)

Let `W(g, p) = M + 10 I` be the measured Cantor cost per group operation on
the walk mix, in `FPM_1` units. A faster law is bounded by a **floor**: the [pcc:unverified]
field work it must still do. Two floors are computed, and the bound reported
is the **larger** of the two factors, i.e. the more generous to a faster law. [pcc:unverified]

**Floor A, calibrated (the primary).** `FastJ` at g = 3 is an existing
explicit-formula law. Its measured cost is expressed as
`A(3) = (fast_mul + 10 fast_inv) / (g + 1)^2` per squared-degree unit, the
natural unit of a schoolbook product of two degree-g polynomials. Floor A at
genus g is `A(3) * (g + 1)^2`, and `B_A(g) = W(g, p) / (A(3) * (g + 1)^2)`.
Calibration uses g = 3 only; g = 4 is the out-of-sample check IC4.

**Floor B, structural.** A faster law is credited with removing, in full: [pcc:unverified]
the extended gcd of `u1` and `u2` (`xgcd_mul`, `xgcd_inv`), the whole
reduction loop (`reduce_mul`, `reduce_inv`), the final monic normalisation
(`final_monic_*`), and all inversions but one. It is **not** credited with
removing the composition's own polynomial products, which every formulation
of the group law must still evaluate in some form. Floor B is therefore
`compose_mul - xgcd_mul + 10`, and `B_B(g) = W(g, p) / floor_B(g)`.

`B(g, p) = max(B_A(g), B_B(g, p))`, reported per cell with both components.

**What the bound does not cover**, stated before the data:
- It does not cover a change of the *asymptotic* polynomial-arithmetic method
  (Karatsuba, FFT, fast Euclidean). At g = 6-10 with degrees of 6 to 21 those
  are not faster than schoolbook in practice, but the bound assumes [pcc:unverified]
  schoolbook and says nothing about a law built on them.
- It does not cover batching an inversion across many group operations
  (Montgomery's trick), which can push inversions per operation below one.
  Floor A and Floor B both keep one inversion. A reading with the inversion
  term removed entirely is reported as a sensitivity, not as the bound.
- It does not cover a different *walk* (large steps, distinguished points,
  automorphisms): this is a per-group-operation price bound only.
- It does not cover the IC arm's own non-group-law work being repriced.
- Floor A assumes that an explicit-formula law at genus g is no cheaper per
  `(g + 1)^2` than `FastJ` is at genus 3. The literature runs the other way:
  explicit formulas grow superlinearly in the number of coefficients and are
  not written past small genus, so this assumption is generous to the faster [pcc:unverified]
  law. It is an assumption, not a theorem, and it is the bound's main weakness.
- Neither floor is an information-theoretic lower bound. They are accounting
  floors. The claim is "no faster law in this family recovers more than [pcc:unverified]
  B(g, p)", not "no algorithm can".

## 7. Repricing rule (frozen)

For a cell with recorded group-law cost `c = cantor_mul + 10 cantor_inv` and
other counted cost `o = rel_mul + la_mul` on the IC arm, and a rho reference
that is entirely group-law work, a law faster by a factor `F` moves the cell's [pcc:unverified]
ratio from `E` to

`E(F) = E * (c + F * o) / (c + o)`.

`E(F)` is increasing in `F`, so the cell's best case under the bound is
`E(B)`. The per-cell verdict is frozen as:

- **cannot flip** — `E(B) < 1`: no faster law in the bounded family brings the [pcc:unverified]
  cell's IC arm to its matched rho.
- **can still flip** — `E(B) >= 1`.

The row's verdict:

- **ROBUST, no law needed** — every at-risk cell returns "cannot flip".
- **still open** — at least one cell returns "can still flip"; the cells are
  named and a faster law at those genera is recommended. [pcc:unverified]

`E`, `c` and `o` are taken per (cell, arm, curve, seed) from the retained raw
rows and aggregated as `P1/analyze.py` aggregates them; the best arm per cell
is the one with the smallest recorded `E`, which is the arm AUDIT.md records.

## 8. Method-soundness gate (frozen, IC4)

The bound is reported for g = 6-10 **only if** both hold:

1. `B_A(3) >= 2.512` and `B_B(3) >= 2.512`, the measured genus-3 factor. A
   bound below a measured value is not a bound.
2. The out-of-sample prediction at g = 4 satisfies `B(4) >= F_measured(4)`,
   where `F_measured(4)` is the Cantor / FastJ `FPM_1` factor measured here at
   genus 4.

If either fails, `RESULTS.md` reports the method as **unsound**, reports the
failure, and does **not** report the genus 6-10 numbers as a bound.

## 9. Execution and records

Measurements run under
`python3 tools/benchrec.py run benchmarks/records/20261231T0104Z-rho-audit-row8-genus6-10.json <launcher>`
with `launch.sh` as the launcher. Every command is also appended to
`commands.jsonl`. Host: shared 4-vCPU container, at most 2 threads,
`taskset -c 2,3`. Wall time is secondary and unverified; counted units carry
every verdict.

## 10. What is not attempted in this phase

No faster group law is written. No new rho or IC run is launched: the IC and [pcc:unverified]
rho sides of the repricing are the retained raw rows of row 8's own run. If
the row returns "still open", writing and measuring the law is phase 2.
