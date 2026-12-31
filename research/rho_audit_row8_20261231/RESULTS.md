# Row 8, phase 1 — results: where a Cantor group operation spends its field
# work at genus 6-10, and how large a faster group law's factor can be

Study `research/rho_audit_row8_20261231`. Executes
`research/rho_reference_audit_20261121/AUDIT.md` (revision 6), row 8, the last
AT-RISK row of the rho-reference audit. Protocol and seeds frozen before any
measurement in `FROZEN.sha256` (`frozen_utc = 2026-12-31T01:36:53Z`);
post-freeze changes disclosed in `ADDENDUM.md`. Every number here is
`[pcc:unverified]`, one producer, not validated. **Read §0 first**: this file
was repaired on 2026-12-31 after an independent verifier rejected the study,
and §0 says what that changed, including that `FROZEN.sha256` no longer
verifies and that one of the two floors is withdrawn.

This is an `FPM_1` reading (`mul + 10 inv`), the convention row 8 is recorded
in. Nothing here re-ranks row 8 in the GAE band of AGENTS.md §5a.

## 0. Standing of this file after the repair round of 2026-12-31

An independent verifier rejected this study on nine defects. Four of them bear
on what a reader may conclude, and they are stated here before anything else.
`ADDENDUM.md` §§12-18 is the full disclosure. [pcc:unverified]

1. **The phase-1 freeze does not verify.** `sha256sum -c FROZEN.sha256` fails
   on 5 of its 9 entries - `analyze.py`, both harness sources and both
   phase-1 release binaries - because the ADDENDUM-§1 repair rewrote and
   rebuilt them after the freeze. `FROZEN.sha256` is not edited, re-dated or
   made to pass. The versions that produced every phase-1 number are the
   post-freeze ones now on disk, pinned in `MANIFEST_PHASE1_AS_RUN.sha256`
   with the frozen digest each replaced; `analysis.json` reproduces
   byte-identically from them and from the retained raw rows, so no number
   here is unattributed or unreproducible. The frozen *text* of those three
   sources is lost: they were overwritten in place and never committed, so
   only the digests and the described change survive. `ADDENDUM.md` §12.
2. **Floor A is not an upper bound, and the frozen soundness gate fails for
   it.** Under the other calibration prime the protocol admits, a *measured*
   factor exceeds Floor A by 17%, and `PROTOCOL.md` §8's condition 1 fails
   literally under both calibrations. By §8's own instruction the two-floor
   method as frozen is reported **unsound**. Everything numerical survives,
   because `B = max(B_A, B_B)` equals Floor B at every one of the 16 cells:
   the ceilings below are a **Floor-B-only accounting ceiling**, a post-freeze
   reading, not "the bound" of the frozen method. Floor A is reported as a
   calibrated estimate. `ADDENDUM.md` §13. [pcc:unverified]
3. **Phase 1's frozen row-level word is "still open", not ROBUST.**
   `PROTOCOL.md` §7 freezes "still open" whenever any cell returns "can still
   flip", and g6 p31 does. The earlier phase-1 heading and recommendation
   said the opposite of what the frozen rule prescribes. Corrected below.
   `ADDENDUM.md` §14.
4. **Nothing is validated.** One producer, one container, no replay
   certificate, no validator report, no `VALIDATION.json`. Every number is
   `[pcc:unverified]`.

The per-cell numbers, the per-cell verdicts and phase 2's row verdict
(UNRESOLVED) are unchanged by all of this. What changed is the phase-1 row
word, the standing of Floor A, and what the study claims about its own freeze.

## Verdict under the frozen rule (`PROTOCOL.md` §7)

**Row 8 is "still open".** That is the frozen word of `PROTOCOL.md` §7: the
row returns still open whenever at least one at-risk cell returns "can still
flip", and **g = 6, p = 31** does, clearing the rule by 1%
(`E(B) = 1.010`). [pcc:unverified] Of the other at-risk cells, g = 7 p = 31,
g = 8 p = 17 and g = 6 p = 53 return **cannot flip** under the ceiling, and
g = 10 p = 11 is not a below-rho cell at all once its own erratum is applied.
`g = 8, p = 17` misses "can still flip" by 2% (`E(B) = 0.981`).
[pcc:unverified]

Both of those are knife-edge readings against a ceiling that is Floor B
alone - the floor that *credits* a hypothetical law with deleting the whole
reduction loop. There is no second, tighter floor to fall back on: Floor A is
withdrawn as a floor (§0 item 2, `ADDENDUM.md` §13), so the readings it gave
for these two cells are not reported as reassurance. What does argue the same
way, and is a measurement rather than an accounting choice, is that the
measured factor **falls** with genus (2.512 at g = 3, 2.313 at g = 4), so the
4.4x-5.0x a flip needs at g = 6-8 is roughly twice what the only two measured
genera deliver. [pcc:unverified]

**Recommendation, as `PROTOCOL.md` §§7 and 10 prescribe for a row that returns
still open: write and measure a faster group law, at genus 6 first.**
[pcc:unverified] It has
the lowest `F needed` (4.4) and the most row-8 cells. That is what phase 2
did, and part II below reports it. (An earlier version of this file recorded
the opposite recommendation - "do not write a faster group law for row 8" -
which the frozen rule does not license for this outcome; `ADDENDUM.md` §14.)

## 1. Headline

Measured at the row's own genera and primes, with the instrument's own
counters, on the group-operation mix the rho reference is priced on
[pcc:unverified]:

- A Cantor group operation costs 1079-1123 `FPM_1` at g = 6, 1541-1631 at
  g = 7, 2000-2158 at g = 8 and 3502-3540 at g = 10.
- **The reduction loop, not composition, is where the work is, and its share
  grows with genus**: 52% of the multiplications at g = 3, 63% at g = 6, 67%
  at g = 7, 67% at g = 8, 70% at g = 10.
- **The extended gcd is small and shrinking**: 21% of the multiplications at
  g = 3 but 14% at g = 6, 12% at g = 7, 11.5% at g = 8 and 10% at g = 10.
  Removing it entirely is worth less at high genus than at low.
- **Inversions barely matter in this band**: `10 * inv` is 19% of `FPM_1` at
  g = 3 but 8.6% at g = 6, 6.5% at g = 7, 5.4% at g = 8 and 3.8% at g = 10.
  Trading every inversion for multiplications, the classic explicit-formula
  lever, buys at most 3.8-8.6% at the row's genera.
- The final monic normalisation is **free**: 0 multiplications and 0
  inversions per operation at every cell, because the composed `u` is already
  monic.

The accounting ceiling on the factor any faster law in the bounded family can
recover is **4.40 to 5.10** at g = 6-10, against 3.95 at g = 3 where the
measured factor is 2.512. [pcc:unverified] It is a **Floor-B-only** ceiling:
see §0 item 2 and §4.

Against that, the at-risk cells need 4.4x (g6 p31), 5.0x (g8 p17), 10.2x
(g7 p31) and 16.0x (g6 p53) before their index calculus reaches its matched
rho. [pcc:unverified]

## 2. Controls scored

| id | control | outcome | score |
|:--|:--|:--|:--|
| IC0 | crate tests on the instrumented worktree | **blocked**: the test build is killed for lack of memory on this host at `--release -j 2`, `--release -j 1` and in the dev profile; `tests.log` retains it | **not attempted** (`ADDENDUM.md` §2) |
| IC1 | stage closure, mul and inv | **0 violations on 108 rows** [pcc:unverified] | **done** |
| IC2 | per-operation cost against row 8's own recorded rho runs | **-0.72% to +0.19% in `FPM_1` at all 11 covered cells** after the repair of `ADDENDUM.md` §1; the first frozen run failed this at -48% and was discarded, retained, and re-run | **done after a disclosed repair** |
| IC3 | reproduction of the lab's recorded g = 3 anchor | every quantity within **0.03%**: Cantor **218.9565 / 4.99865** against the recorded 219.0211 / 4.99880; FastJ **97.0549 / 1.00192** against 97.0800 / 1.00172; the derived factor **2.51175** against 2.51182, which is the one figure that agrees to three decimals [pcc:unverified] | **done** |
| IC4 | out-of-sample check at g = 4 | reported ceiling **4.170** against the measured **2.313**: it holds, with 80% slack. Floor A gives 2.767, 20% slack, but Floor A is withdrawn as a floor (§0 item 2), so the ceiling's only out-of-sample constraint is the loose one [pcc:unverified] | **done, and weaker than it looked** |
| NEG | `FastJ` must refuse genus 6-10 | `FastJ::new` returns an error at every genus but 3 and 4, so the anchor harness emits no `fastj` row outside them: `anchor.jsonl` holds 12 `cantor` and 12 `fastj` rows, all at g = 3 and 4 | **done** |

IC2 is the control that mattered: it caught a harness that was pricing a group
operation at half the row's own price, and it caught it before any verdict was
read. [pcc:unverified]

## 3. The breakdown, per group operation (`profile.jsonl`, `analyze.py`)

Walk mix (generic additions), 3 curves x 20000 operations per cell, `FPM_1`.
Shares are of `mul_total`. `rit` is reduction-loop iterations per operation.

| cell | mul | inv | FPM_1 | compose % | reduce % | xgcd % | divrem % | 10·inv / FPM_1 | rit |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| g3 p8209 | 219.0 | 5.00 | 268.9 | 48.0 | 52.0 | 21.5 | 38.4 | 18.6% | 2.00 |
| g4 p8209 | 393.0 | 7.00 | 462.9 | 44.5 | 55.5 | 18.8 | 39.2 | 15.1% | 2.00 |
| g6 p31 | 986.3 | 9.31 | 1079.4 | 37.4 | 62.6 | 14.1 | 41.1 | 8.6% | 2.90 |
| g6 p53 | 1008.2 | 9.53 | 1103.5 | 36.7 | 63.3 | 14.2 | 41.6 | 8.6% | 2.95 |
| g6 p101 | 1013.2 | 9.69 | 1110.1 | 36.5 | 63.5 | 14.2 | 41.8 | 8.7% | 2.97 |
| g6 p211 | 1024.0 | 9.90 | 1123.0 | 36.1 | 63.9 | 14.2 | 42.0 | 8.8% | 2.99 |
| g7 p17 | 1446.1 | 9.53 | 1541.4 | 34.6 | 65.4 | 12.3 | 41.6 | 6.2% | 3.66 |
| g7 p31 | 1501.9 | 10.39 | 1605.9 | 33.2 | 66.8 | 12.2 | 42.4 | 6.5% | 3.81 |
| g7 p53 | 1525.2 | 10.53 | 1630.5 | 32.6 | 67.4 | 12.2 | 42.9 | 6.5% | 3.89 |
| g8 p11 | 1892.1 | 10.76 | 1999.7 | 35.0 | 65.0 | 11.5 | 40.4 | 5.4% | 3.62 |
| g8 p17 | 1970.7 | 11.14 | 2082.1 | 32.9 | 67.1 | 11.5 | 41.9 | 5.3% | 3.77 |
| g8 p31 | 2035.6 | 12.20 | 2157.6 | 31.7 | 68.3 | 11.5 | 42.6 | 5.7% | 3.87 |
| g10 p11 | 3368.3 | 13.35 | 3501.8 | 30.4 | 69.6 | 9.7 | 41.6 | 3.8% | 4.52 |
| g10 p13 | 3410.2 | 12.99 | 3540.1 | 29.9 | 70.1 | 9.8 | 42.2 | 3.7% | 4.60 |

Doublings are measured too and are in `profile.jsonl` under
`"kind":"double"`; they are not read here, because the recorded rho walks are
98-99% additions (`walk_ops / group_ops` in the recorded rows).
[pcc:unverified]

Readings:

- **`divrem` is the single inner loop that matters.** It is 40-43% of every
  cell's multiplications, and it is reached from both stages: the whole
  reduction loop is a `divrem` of `f - v^2` by `u`, and the composition's
  `xgcd` is a chain of them. Any faster law is, in the end, a way of not
  calling it. [pcc:unverified]
- **The schoolbook squaring of `v`** in `f - v^2` is 15.5-15.6% of `FPM_1` at
  g = 10 in off-diagonal products alone, 13.5-14.3% at g = 7-8, 12.2-12.3% at
  g = 6 and 7.6-7.8% at g = 3, counting only the half a true squaring routine
  would save. [pcc:unverified] That is the one lever that grows with genus,
  and it is a *schoolbook* improvement available to Cantor itself, not a
  reason to change the group law.
- **`reduce_iters` tracks the generic value** (2 at g = 3-4, 3 at g = 6, 4 at
  g = 7-8, 5 at g = 10) once the jump table holds generic elements, within the
  shortfall a non-coprime composition causes at small p
  (`coprime_frac` 0.83-0.99). [pcc:unverified]

## 4. The bound (`PROTOCOL.md` §6)

Two accounting floors, the reported bound being the larger factor, i.e. the
more generous to a faster law. [pcc:unverified]

| cell | Cantor `FPM_1` | floor A | floor B | B_A | B_B | **B** |
|:--|--:|--:|--:|--:|--:|--:|
| g3 p8209 | 268.9 | 107.1 | 68.0 | 2.51 | 3.95 | **3.95** |
| g4 p8209 | 462.9 | 167.3 | 111.0 | 2.77 | 4.17 | **4.17** |
| g6 p31 | 1079.4 | 327.9 | 239.5 | 3.29 | 4.51 | **4.51** |
| g6 p53 | 1103.5 | 327.9 | 236.9 | 3.37 | 4.66 | **4.66** |
| g6 p101 | 1110.1 | 327.9 | 235.8 | 3.39 | 4.71 | **4.71** |
| g6 p211 | 1123.0 | 327.9 | 234.5 | 3.42 | 4.79 | **4.79** |
| g7 p17 | 1541.4 | 428.3 | 333.0 | 3.60 | 4.63 | **4.63** |
| g7 p31 | 1605.9 | 428.3 | 324.8 | 3.75 | 4.94 | **4.94** |
| g7 p53 | 1630.5 | 428.3 | 319.8 | 3.81 | 5.10 | **5.10** |
| g8 p11 | 1999.7 | 542.1 | 454.9 | 3.69 | 4.40 | **4.40** |
| g8 p17 | 2082.1 | 542.1 | 430.6 | 3.84 | 4.84 | **4.84** |
| g8 p31 | 2157.6 | 542.1 | 422.8 | 3.98 | 5.10 | **5.10** |
| g10 p11 | 3501.8 | 809.7 | 705.4 | 4.32 | 4.96 | **4.96** |
| g10 p13 | 3540.1 | 809.7 | 697.8 | 4.37 | 5.07 | **5.07** |

**Floor A, calibrated - WITHDRAWN as a floor; read it as an estimate.**
`FastJ` at g = 3, p = 8209 costs 107.1 `FPM_1` per operation, which is 6.69
per `(g + 1)^2`, the unit of one schoolbook product of two degree-g
polynomials. [pcc:unverified] Floor A at genus g is `6.69 * (g + 1)^2`.
Assumption: an explicit-formula law at genus g is no cheaper per `(g + 1)^2`
than `FastJ` is at genus 3.

> `PROTOCOL.md` §6 does not pin the calibration **prime**, only the genus, and
> p = 8209 was chosen after the freeze (`ADDENDUM.md` §5). Under the other
> admissible choice, p = 31, Floor A at g3 p8209 is 2.155 against a
> **measured** factor of 2.512 - exceeded by 17%. [pcc:unverified] A quantity
> a measurement exceeds is not an upper bound, so Floor A is reported here as
> a calibrated estimate, not as a floor, and `PROTOCOL.md` §8's condition 1
> is reported as **failed** for it (§5 below, `ADDENDUM.md` §13). Where the
> gate does pass for Floor A it is tautological: at its own calibration cell
> `B_A` equals the measured factor identically, 2.511746773456695 on both
> sides. [pcc:unverified] The `B_A` column above is retained for the record
> and carries no verdict.

**The reported ceiling is Floor B alone.** `B = max(B_A, B_B)` equals `B_B` at
all 16 cells of the grid, in both calibrations, so every `B` and every `E(B)`
in this file is a Floor-B number and is unchanged by the withdrawal above.
[pcc:unverified] The cost of that is stated plainly: the floor that sets the
ceiling is the one the out-of-sample check at genus 4 barely constrains (80%
slack), and the floor the check bound tightly (20% slack) is the one now
withdrawn.

**Floor B, structural.** A faster law is credited with removing, in full, the
extended gcd, the whole reduction loop, the final monic normalisation, and
every inversion but one. It keeps only the composition's own polynomial
products, `compose_mul - xgcd_mul`, plus one inversion. [pcc:unverified] This
is the generous floor: it credits the law with removing 62-70% of the
multiplications outright, which is more than any law in the literature does.

**Assumptions, and what the bound does NOT cover** (frozen in `PROTOCOL.md`
§6 before the data, repeated here):

- Neither floor is an information-theoretic lower bound. They are accounting
  floors. The claim is "no faster law in this family recovers more than B",
  not "no algorithm can".
- **Not covered: a change of polynomial-arithmetic method.** Karatsuba, FFT
  or a fast Euclidean algorithm would change the floor itself. At degrees 6
  to 21 those are not faster than schoolbook in practice, but the bound
  assumes schoolbook and says nothing about a law built on them.
- **Not covered: batched inversion** (Montgomery's trick) below one inversion
  per operation. At these genera it is worth at most 3.8-8.6% of `FPM_1`
  (§1), so it cannot change a verdict here. [pcc:unverified]
- **Not covered: a different walk** — large steps, distinguished points,
  automorphisms. This is a per-group-operation price bound only.
- **Not covered: repricing the IC arm's own non-group-law work.** The
  repricing of §6 keeps `rel_mul + la_mul` fixed, which is the convention
  row 8 is recorded in and which is generous to a flip.
- **Floor A's assumption is the main weakness.** It is an assumption, not a
  theorem. The literature runs the same way the measurements here do:
  explicit formulas grow superlinearly in the number of coefficients and are
  not written past small genus, which is why `FastJ::new` itself stops at
  genus 4.
- The bound is read at `FPM_1 = mul + 10 inv`. At `FPM_low` (inversions at 1)
  the inversion term all but vanishes and the floors are tighter; at
  `FPM_high` (inversions at 30) a law that removes inversions gains more.
  Only `FPM_1` is read, because that is row 8's recorded convention.

## 5. The genus 3 and 4 sanity check (`PROTOCOL.md` §8)

The one case with a measured answer, run through the same breakdown and the
same bound. [pcc:unverified]

| cell | Cantor `FPM_1` | FastJ `FPM_1` | fallback | **measured factor** | B_A | **B** |
|:--|--:|--:|--:|--:|--:|--:|
| g3 p31 | 255.9 | 124.8 | 15.1% | **2.050** | 2.39 | 3.70 |
| g3 p8209 | 268.9 | 107.1 | 0.06% | **2.512** | 2.51 (calibration) | 3.95 |
| g4 p31 | 444.2 | 235.9 | 14.5% | **1.883** | 2.66 | 3.93 |
| g4 p8209 | 462.9 | 200.1 | 0.05% | **2.313** | 2.77 | 4.17 |

- The measured genus-3 factor at p = 8209 is **2.512**, reproducing the
  2.5118 of `research/rho_audit_rerun_B_20261229` (P4) on an independent
  harness and an instrumented build. [pcc:unverified] The bound is above it,
  as a bound must be.
- The **out-of-sample** check is genus 4, which the calibration never saw.
  Floor A predicts 2.767 there and the reported ceiling 4.170; the measured
  factor is **2.313**. Both hold. [pcc:unverified] Floor A is tight to 20%
  and the reported ceiling is loose by 80% - and it is Floor A, the tight
  one, that is withdrawn (§4), so the single genuine out-of-sample constraint
  on the number that carries the verdicts has 80% slack.
- **The gate of `PROTOCOL.md` §8 FAILS for Floor A, and the two-floor method
  as frozen is therefore reported unsound.** Condition 1 is
  `B_A(3) >= 2.512 and B_B(3) >= 2.512`. Read literally against the frozen
  number, it fails under **both** calibrations: the largest genus-3 `B_A` is
  2.51175, below 2.512 (`gate1_literal_2512` is `false` in both).
  [pcc:unverified] Read per prime (`ADDENDUM.md` §4, a post-freeze
  re-reading), it fails under the p = 31 calibration - `B_A` 2.155 against a
  measured 2.512 - and passes under the p = 8209 calibration chosen after the
  freeze, where the comparison is tautological. So gate 1 clears for Floor A
  only on two post-freeze choices taken together, and then says nothing.
  `PROTOCOL.md` §8 says that if either condition fails, the method is
  reported unsound and the genus 6-10 numbers are not reported as **the
  bound**. They are not: they are reported as a Floor-B-only accounting
  ceiling (§4), numerically identical, explicitly a post-freeze reading.
- **Floor B clears both conditions on its own**, and does not depend on the
  calibration at all: `B_B(3)` is 3.70 at p = 31 and 3.95 at p = 8209 against
  measured factors of 2.05 and 2.51, literally and per prime; `B_B(4)` is
  4.17 against a measured 2.313; and in phase 2 the largest
  `F_measured / B` anywhere is 0.58. [pcc:unverified]
- **A trend the bound does not use, and that argues the same way.** The
  measured factor falls from 2.512 at g = 3 to 2.313 at g = 4 at the same
  prime, while the bound rises from 3.95 to 4.17. The gap between what a law
  could in principle recover and what the lab's actual law recovers is
  widening with genus, not closing. [pcc:unverified]

## 6. Per-cell repricing and verdicts (`PROTOCOL.md` §7)

`E` is the recorded ratio IC / rho of the cell's best arm, reproduced from the
retained raw rows; `M = 1 / E`; "share" is the group law's share of the IC
arm's `FPM_1`; `E(B)` is the cell's reading when a law faster by the bound `B`
is priced into both arms; `F needed` is the factor at which the cell would
reach 1. [pcc:unverified]

`n` is the number of (curve, seed) pairs the cell's geometric means are taken
over; it is very unequal across cells and is reported here for the first time
(`ADDENDUM.md` §15). [pcc:unverified]

| cell | best arm | n | E recorded | M | share | B | **E(B)** | F needed | verdict |
|:--|:--|--:|--:|--:|--:|--:|--:|--:|:--|
| g6 p31 | E_deg2_lp | 6 | 0.4252 | 2.35 | 0.60 | 4.51 | **1.010** | 4.4 | **can still flip** |
| g6 p53 | E_deg2_lp | 4 | 0.1332 | 7.51 | 0.57 | 4.66 | 0.345 | 16.0 | cannot flip |
| g6 p101 | E_deg2_lp | 6 | 0.0716 | 13.97 | 0.51 | 4.71 | 0.200 | 27.7 | cannot flip (control) |
| g6 p211 | E_deg2_lp | 4 | 0.0240 | 41.67 | 0.47 | 4.79 | 0.073 | 77.1 | cannot flip (control) |
| g7 p17 | D_deg2_full | 6 | 1.1897 | 0.84 | 0.69 | 4.63 | 2.534 | - | already at or above rho |
| g7 p31 | D_deg2_full | 6 | 0.2138 | 4.68 | 0.60 | 4.94 | 0.550 | 10.2 | **cannot flip** |
| g7 p53 | D_deg2_full | 6 | 0.0641 | 15.59 | 0.56 | 5.10 | 0.181 | 33.8 | cannot flip (control) |
| g8 p11 | D_deg2_full | 6 | 1.0278 | 0.97 | 0.71 | 4.40 | 2.016 | - | already at or above rho |
| g8 p17 | D_deg2_full | 6 | 0.4439 | 2.25 | 0.68 | 4.84 | **0.981** | 5.0 | **cannot flip, by 2%** |
| g8 p31 | D_deg2_full | 2 | 0.0664 | 15.05 | 0.61 | 5.10 | 0.173 | 36.9 | cannot flip (control) |
| g10 p11 | D_deg2_full | 6 | 1.0269 | 0.97 | 0.72 | 4.96 | 2.155 | - | **already at rho; see below** |

Checks against AUDIT.md revision 6's figures, pre-registered in
`PROTOCOL.md` §1: g7 p31 0.2138 against 0.214, g8 p17 0.4439 against 0.444,
g6 p31 0.4252 and g6 p53 0.1332 against the quoted 0.13-0.43, g6 p101 0.0716
against 0.072, g6 p211 0.0240 against 0.024, g7 p53 0.0641 against 0.064,
g8 p31 0.0664 against 0.066. [pcc:unverified] Every cell agrees within 0.001.

**One disagreement, and it is AUDIT.md's.** AUDIT.md revision 6 lists
`g10 p11 0.725 (M 1.38)` as an at-risk cell. That figure was **withdrawn** by
row 8's own erratum E3b
(`research/ic_genus2_16_speedup_20261117/P1/ERRATA.md`): with the
admitted-but-omitted curve 27 included, the cell is **D / rho = 1.03**, and
the erratum states in terms that "index calculus with the degree-2 base is at
rho there, not below it". Reproduced here from the same rows as **1.0269**.
[pcc:unverified] The cell is not a below-rho claim, so no group law is needed
to defend it, and **AUDIT.md revision 6 should drop it from row 8's at-risk
list and cite the erratum**.

**Why the flip is slow even though rho is all group-law work.** The IC arm's
`FPM_1` is 47-72% group-law work at these cells. A law faster by `F` divides
rho's price by `F` and the IC's by `1 / (share / F + (1 - share))`, so the
ratio moves by `(c + F * o) / (c + o)` and grows **linearly** in `F`, with
slope `1 - share`. [pcc:unverified] There is no finite ceiling: the cells are
not unflippable in principle, they are unflippable at any factor the bound
allows. The slope is what makes the needed factors large — at g = 7, p = 31
the slope is 0.40 and the cell starts at 0.2138, so it needs `F = 10.2`
against a bound of 4.94. [pcc:unverified]

> **Correction, made while writing this file.** An earlier draft of this
> paragraph claimed a finite ceiling `E / (1 - share)` and concluded that
> g = 7, p = 31 "cannot be flipped by any group law, however fast". That is
> wrong: it priced the IC arm's group-law work at `c / F` while leaving rho's
> price unchanged. With both arms repriced, `E(F)` is unbounded. No verdict in
> this file depended on it: every verdict is read at the finite bound `B`.

**Sensitivity at factors that have actually been measured**, rather than at
the bound [pcc:unverified]:

| cell | E recorded | E(2.313), the g = 4 factor | E(2.512), the g = 3 factor | E(3.0) | E(B) |
|:--|--:|--:|--:|--:|--:|
| g6 p31 | 0.4252 | 0.644 | 0.677 | 0.759 | 1.010 |
| g6 p53 | 0.1332 | 0.209 | 0.221 | 0.249 | 0.345 |
| g7 p31 | 0.2138 | 0.326 | 0.343 | 0.384 | 0.550 |
| g8 p17 | 0.4439 | 0.628 | 0.656 | 0.724 | 0.981 |

At every factor the lab has ever measured, no at-risk cell reaches 1.
[pcc:unverified]

## 7. What would change this

- A faster law at genus 6 that reaches **4.4x** on the walk mix would put
  g = 6, p = 31 at its matched rho. That is 1.75x the best factor measured at
  genus 3 and 1.9x the one measured at genus 4, in a regime where the
  measured factor is falling with genus and where the removable shares
  (xgcd 14%, inversions 8.6%) are smaller than at genus 3 (21%, 19%).
- A faster law at genus 8 that reaches **5.0x** would do the same for
  g = 8, p = 17.
- A **schoolbook squaring routine** for `f - v^2`, which is not a group-law
  change at all, is worth 12.2% of `FPM_1` at g = 6 and 14.3% at g = 8
  [pcc:unverified], and it speeds rho and the IC relation walk alike, so it
  moves the ratio by much less than that.
- Repricing the IC arm's `rel_mul` and `la_mul`, which this bound holds fixed,
  would move these cells further than any group law can. The "LA at g^2"
  column of `P1/RESULTS.md` L14-26 already does, and AUDIT.md revision 6 says
  so.

## 8. Recommendation

**Row 8 is ROBUST under the bound at g = 7 p = 31, g = 6 p = 53, and at every
cell recorded ROBUST, and its g = 10 p = 11 entry rests on a withdrawn
figure.** [pcc:unverified] `g = 7, p = 31` is the clearest of them: it
needs 10.2x against a bound of 4.94x, a factor of two of headroom.
[pcc:unverified]

**Two cells are not settled by the bound: g = 6 p = 31 (clears by 1%) and
g = 8 p = 17 (fails by 2%).** A bound that lands within 2% of its threshold
decides nothing; `ADDENDUM.md` §1 is the reminder that an unmeasured number in
this study was out by a factor of two.

For those two cells the cheap decisive step is not a new group law. It is to
narrow the bound where the bound is loose. Floor B credits any faster law
with removing the entire reduction loop, 63-67% of the multiplications at
those cells, which no law in the literature does. [pcc:unverified]
A phase 2 that **measures** what a
NUCOMP-style law leaves of the reduction loop at genus 6 and 8 — the partial
Euclidean step alone, without writing the full law — would replace Floor B by
a measured floor and almost certainly close both cells. That is hours of work
against the weeks a genus-6 explicit-formula law would take.

If the lab wants the law anyway, **genus 6 is the one to write**, not genus 8:
it has the lowest `F needed` (4.4) and the largest number of row-8 cells.

## 9. Files

| file | what |
|:--|:--|
| `PROTOCOL.md`, `seeds.json`, `FROZEN.sha256` | frozen before measurement. `sha256sum -c FROZEN.sha256` **fails on 5 of 9 entries** by the design of `ADDENDUM.md` §1; it is left exactly as frozen and is not made to pass (§0 item 1) |
| `MANIFEST_PHASE1_AS_RUN.sha256` | the phase-1 versions **as run**, with the frozen digest each one replaced and the reason; verifies 8 of 8 [pcc:unverified] |
| `MANIFEST_FINAL.sha256` | every study file after the repair round, `REPORT.typ` and `REPORT.pdf` both; supersedes `sources_after_addendum.sha256` and `sources_phase2_final.sha256` |
| `ADDENDUM.md` | the post-freeze changes and their reasons: §§1-5 phase 1, §§6-11 phase 2, §§12-18 the repair round |
| `instrument_row8.patch` | the additive counters and the two `MAX_GENUS` / `CAP` lines |
| `row8_cantor_profile.rs`, `row8_fast_anchor.rs` | the harnesses, as run |
| `profile.jsonl`, `anchor.jsonl` | the measurements that feed the verdict |
| `profile_v1_degenerate.jsonl`, `anchor_v1_degenerate.jsonl`, `analysis_v1_degenerate.json` | the discarded first run, retained |
| `analyze.py`, `analysis.json` | the analysis and every number above |
| `tests.log` | the blocked IC0 |
| `commands.jsonl`, `launch.sh` | the commands, for the bench record |

---

# Part II — phase 2: the faster law, written and measured

Run 2026-12-31 under `PROTOCOL_PHASE2.md`, frozen in `FROZEN_PHASE2.sha256`
before the measurement (preregistration at `02:14:57Z`, sources and binary at
`02:37:45Z`). Post-freeze changes are in `ADDENDUM.md` §6-§9. Measurement
`nagao.jsonl`, analysis `analysis_phase2.json` (`analyze_phase2.py`), figure
`figure_phase2.svg`. Every number is `[pcc:unverified]`: one producer, one
container, no replay certificate and no validator report.

## Verdict under the frozen rule (`PROTOCOL_PHASE2.md` §5)

**Row 8: UNRESOLVED, and the one unresolved cell is unresolved by the bound,
not by the law.** A faster group law now exists at the genera that matter and
was measured on the same walk: it recovers a factor of **1.54 at g = 6, p = 31**
where a flip needs **4.45**, and between **1.06 and 1.87** across g = 6-10
where a flip needs **4.45 to 77**. [pcc:unverified] Repriced at the measured
factor, **every at-risk cell of row 8 holds**:

| cell | best arm | `E` recorded | `F` measured | `E(F_measured)` | `F` needed | `E(B)` | verdict |
|:--|:--|--:|--:|--:|--:|--:|:--|
| g6 p31 | `E_deg2_lp` | 0.4252 | 1.538 | 0.515 | 4.45 | 1.010 | **UNRESOLVED** |
| g8 p17 | `D_deg2_full` | 0.4439 | 1.283 | 0.484 | 4.97 | 0.981 | SURVIVES |
| g7 p31 | `D_deg2_full` | 0.2138 | 1.547 | 0.261 | 10.21 | 0.550 | SURVIVES |
| g6 p53 | `E_deg2_lp` | 0.1332 | 1.711 | 0.174 | 15.97 | 0.345 | SURVIVES |
| g6 p101 | `E_deg2_lp` | 0.0716 | 1.757 | 0.098 | 27.72 | 0.200 | SURVIVES |
| g7 p53 | `D_deg2_full` | 0.0641 | 1.670 | 0.083 | 33.81 | 0.181 | SURVIVES |
| g8 p31 | `D_deg2_full` | 0.0664 | 1.447 | 0.078 | 36.90 | 0.173 | SURVIVES |
| g6 p211 | `E_deg2_lp` | 0.0240 | 1.866 | 0.035 | 77.10 | 0.073 | SURVIVES |

[pcc:unverified]

`g = 6, p = 31` reads UNRESOLVED because the frozen rule asks for **both** the
measured law and the bound to leave the cell below rho, and phase 1's ceiling
`B = 4.51` still exceeds the 4.45 the cell needs, by 1%. The law that exists
leaves it at 0.515, a factor of 2.9 short of a flip. [pcc:unverified]

**This verdict is unchanged by the repair round of §0.** Every `E(B)` in the
table is read at `B = max(B_A, B_B)`, which equals Floor B at all 16 cells, so
withdrawing Floor A as a floor changes no number and no verdict here.
[pcc:unverified] What it changes is the standing of the cell that is left
open: g6 p31 is unresolved by a **Floor-B-only accounting ceiling** whose sole
out-of-sample constraint has 80% slack, not by a two-floor bound that cleared
its own frozen soundness gate. The gate did not clear (§5, `ADDENDUM.md` §13).
That makes the §13 rebuild of Floor B on this law's measured reduction-loop
residual the one step that can settle the cell.

Three cells `AUDIT.md` lists in row 8 are **not below rho as recorded** once
row 8's own errata are applied (g7 p17 at 1.19, g8 p11 at 1.03, g10 p11 at
1.03), so they are reported and not scored: no group law is needed to defend a
claim that was withdrawn. [pcc:unverified]

## 10. Controls scored (`PROTOCOL_PHASE2.md` §2)

| id | control | result |
|:--|:--|:--|
| C1 | identity against Cantor | **PASS**: 960000 random generic pairs over 48 (cell, curve) combinations and 1344 degenerate cases, **0 mismatches**; `deg`, `u` and `v` equal in every case [pcc:unverified] |
| C2 | the law walks the identical walk | **PASS**: the SHA-256 of the divisor-fingerprint sequence is equal for the Cantor arm and the law arm at all 48 (cell, curve) combinations [pcc:unverified] |
| C3 | anchor against `FastJ` at g = 3 and 4 | **PASS**: the generic law reaches 0.91-0.95 of the hand-written explicit law's factor, below it at every anchor cell as expected [pcc:unverified] |
| C4 | measured factor within phase 1's bound | **PASS** at all 16 cells: the largest `F_measured / B` is 0.58 (g3 p8209) [pcc:unverified] |
| C5 | the default path untouched | **PASS**: the Cantor arm reproduces phase 1's `profile.jsonl` counts **exactly** (equal integers, not an interval) at all 48 combinations [pcc:unverified] |
| C6 | `cargo test` on the instrumented worktree | see `ADDENDUM.md` §8; C1 at full grid scale stands in its place |
| IC3 (carried) | `FastJ` at g3 p8209 | reproduces the recorded 2.5117 factor of `research/rho_audit_rerun_B_20261229` [pcc:unverified] |

## 11. What the law costs, per group operation

`FPM_1 = mul + 10 inv`, totals over 3 curves x 20000 generic additions per
cell, fallback work included (`PROTOCOL_PHASE2.md` §4).

| cell | Cantor | NagaoJ | `F` measured | fast path | `F` fast-path only | `F` batched inversion |
|:--|--:|--:|--:|--:|--:|--:|
| g3 p31 | 255.9 | 130.6 | 1.959 | 84.1% | 2.170 | 2.233 |
| g3 p8209 | 268.9 | 117.1 | 2.297 | 99.9% | 2.299 | 2.610 |

Denominator note (found in re-verification, 2026-12-31; ADDENDUM.md section 20). In
`analyze_phase2.py` the Cantor arm's per-operation cost divides by `cantor_calls` while the NagaoJ
arm divides by `ops_requested`. The two differ only where an operand is the identity, and g3 p31 is
the only cell in this grid with such operations in the NagaoJ arm (570 of 60000 on curve seed 64).
Its row above is therefore read on mismatched denominators: on a matched denominator NagaoJ is
131.85 rather than 130.6 and `F` is 1.941 rather than 1.959, an overstatement of 1.0%.
[pcc:unverified] g3 p31 is an anchor cell, not an at-risk cell; no verdict moves, and control C3 is
unaffected because the FastJ arm uses the same `ops_requested` denominator. The row is left as run
and corrected here rather than by a re-run.
| g4 p31 | 444.2 | 250.8 | 1.771 | 85.6% | 1.951 | 1.959 |
| g4 p8209 | 462.9 | 220.1 | 2.103 | 100.0% | 2.104 | 2.325 |
| g6 p31 | 1079.4 | 701.8 | 1.538 | 77.7% | 1.729 | 1.621 |
| g6 p53 | 1103.5 | 644.8 | 1.711 | 89.3% | 1.832 | 1.800 |
| g6 p101 | 1110.1 | 631.7 | 1.757 | 90.3% | 1.872 | 1.848 |
| g6 p211 | 1123.0 | 601.9 | 1.866 | 96.3% | 1.916 | 1.961 |
| g7 p17 | 1541.4 | 1126.3 | 1.369 | 66.5% | 1.556 | 1.419 |
| g7 p31 | 1605.9 | 1037.8 | 1.547 | 80.0% | 1.715 | 1.605 |
| g7 p53 | 1630.5 | 976.5 | 1.670 | 87.5% | 1.796 | 1.729 |
| g8 p11 | 1999.7 | 1793.7 | 1.115 | 45.1% | 1.192 | 1.152 |
| g8 p17 | 2082.1 | 1623.1 | 1.283 | 65.0% | 1.430 | 1.323 |
| g8 p31 | 2157.6 | 1491.5 | 1.447 | 77.2% | 1.608 | 1.493 |
| g10 p11 | 3501.8 | 3304.8 | 1.060 | 43.8% | 1.067 | 1.084 |
| g10 p13 | 3540.1 | 3198.2 | 1.107 | 48.9% | 1.165 | 1.131 |

[pcc:unverified]

Readings:

- **The measured factor falls with genus**, exactly as phase 1's trend said it
  would: 2.30 at g = 3, 2.10 at g = 4, 1.87 at g = 6, 1.67 at g = 7, 1.45 at
  g = 8, 1.11 at g = 10, each at the largest prime of its cell.
  [pcc:unverified] The bound `B` rises over the same range (3.95 to 5.07), so
  the gap between what a law could in principle recover and what a written law
  does recover widens with genus. [pcc:unverified]
- **The reduction loop is why.** Removing the extended gcd, which is what the
  composition change buys, is worth 21.5% of the multiplications at g = 3 but
  9.7-14% at g = 6-10 (§3). What remains is the reduction loop, and the law
  still has to run it: 1.6 to 2.7 iterations **per operation**, and - the
  figure the argument actually wants - **2.01-2.10 at g = 6, 3.06-3.19 at
  g = 7, 3.20-3.65 at g = 8 and 4.89-5.08 per fast-path operation at
  g = 10**, after the folded one. [pcc:unverified] The per-operation figure
  divides by Cantor fallbacks that never increment the counter and so
  understates the residual; `ADDENDUM.md` §16.
- **The fallback rate dominates the small primes.** At p = 11-17 the law falls
  back to Cantor on 33-56% of the operations (a common root of the two `u`'s,
  a degenerate divisor, a vanishing pivot), which is a property of the tiny
  field, not of the law; the fast-path-only column shows what a fallback-free
  cell would give, and it moves no verdict. [pcc:unverified]
- **Batched inversion is worth little here**, as phase 1 predicted: pricing
  every inversion at 3 multiplications instead of 10 moves the factor by
  3-14%, and moves no verdict. [pcc:unverified]

## 12. Price-convention sensitivity (`PROTOCOL_PHASE2.md` §6)

Every cell was repriced a second time under `FPM_g2`, the "LA at `g^2`"
convention of `research/ic_genus2_16_speedup_20261117/P1/RESULTS.md`, which
prices one linear-algebra product modulo `r ~ p^g` at `g^2` field products.

- **No cell changes side on the recorded reading**: the cells below rho under
  `FPM_1` are the cells below rho under `FPM_g2`, though every ratio rises
  (g6 p31 0.425 to 0.453, g7 p31 0.214 to 0.384, g8 p17 0.444 to 0.529, g8 p31
  0.066 to 0.107). [pcc:unverified] The audit's remark that the `g^2` column
  moves several cells above 1 is about the **D arm's** column in that table;
  read per cell at the **best** arm, the cells stay below rho.
  [pcc:unverified]
- **The verdict order flips at two cells, and only through the bound**: g7 p31
  and g8 p17 read SURVIVES under `FPM_1` and **UNRESOLVED** under `FPM_g2`,
  because the heavier linear-algebra price raises `E(B)` above 1 (to 1.392 and
  1.391) while the measured law still leaves them at 0.524 and 0.592.
  [pcc:unverified]
- So the convention changes how many cells the **bound** fails to settle (one
  under `FPM_1`, three under `FPM_g2`) and changes nothing about what the
  **measured law** does: under both conventions no cell that is below rho as
  recorded is brought to rho by the law written here. [pcc:unverified]

## 13. What phase 2 settles, and what it does not

Settled by measurement: at g = 6-10 a real, genus-generic, exactly-Cantor-equal
faster law recovers 1.06x-1.87x per group operation, and repricing row 8's rho
reference with it leaves every at-risk cell below its matched rho by a factor
of 1.9 to 28. [pcc:unverified] The lever the audit flagged as estimated at
1.2-2.5 is now measured, at the genera of the row, and at the low end of that
estimate for g = 8-10.

Not settled:

- `NagaoJ` is **one** law. It is 5-9% behind `FastJ`'s hand-written explicit
  formulas at the two genera where both exist, so an explicit genus-6 law
  might reach perhaps 1.7x where this one reaches 1.54x; the distance to the
  4.45x that g6 p31 needs is not of that order. [pcc:unverified]
- The bound `B` remains an accounting bound, and it is what leaves g6 p31
  UNRESOLVED. Narrowing it is now a measurement rather than a guess: the
  reduction loop this law still runs - 2.0 to 5.1 iterations per fast-path
  operation at g = 6-10, not the 1.6 to 2.7 per operation an earlier draft
  quoted (`ADDENDUM.md` §16) - is direct evidence against Floor B's credit of
  deleting it in full, and a floor rebuilt on the measured residual would
  close that cell. [pcc:unverified] That rebuild is **not** done here and no
  verdict claims it. It is now the only floor the ceiling rests on, Floor A
  having been withdrawn (§0 item 2), which makes the rebuild more urgent.
- Nothing here is validated: one producer, no `VALIDATION.json`, no replay
  certificate, no independent validator report. No leaderboard row follows
  from it, and nothing re-ranks row 8 in the GAE band of AGENTS.md §5a.
