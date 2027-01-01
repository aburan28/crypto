# Addendum, 2026-12-31

Changes made after `FROZEN.sha256` (`frozen_utc = 2026-12-31T01:36:53Z`), each
with its reason. Nothing below was decided after seeing a verdict; items 1 and
2 were forced by a control the protocol itself declared, item 3 by missing
source files, item 4 by an under-specification in the protocol's own wording.
All numbers are `[pcc:unverified]`.

## 1. The harness's divisor table was degenerate at small p, and was repaired

The first frozen run failed control IC2 (`PROTOCOL.md` §5): the Cantor cost per
group operation measured here was 0.5% to 48% **below** the cost recorded by
row 8's own rho runs, worst at g = 8, p = 11 (1037.6 against 2007.7 in
`FPM_mid`). [pcc:unverified]

Cause, diagnosed from the same raw rows: the frozen harness drew its 32 jump
divisors with `JCurve::random_divisor`, which sums `g` random affine points.
At p = 11-53 there are too few x with f(x) a square, so points repeat, pairs
with opposite y cancel, and the divisor comes out of degree well below g. The
measured reduction-loop iterations per operation show it directly: 1.63 at
g = 8, p = 11 where a generic addition needs 4, and 1.71 at g = 10, p = 11
where it needs 5. [pcc:unverified]

Repair: the jump table is built as `[k_i] D0` for random odd `k_i`, which is
what an r-adding walk's table is and which yields generic elements of the
Jacobian. The two harness sources were changed in that one place, rebuilt, and
the whole measurement re-run under the same bench record. After the repair IC2
passes at all 11 cells it covers, within -0.72% to +0.19% in `FPM_1`, and the
reduction-loop iterations are 3.62-3.89 at g = 7-8 and 4.52-4.60 at g = 10.
[pcc:unverified]

The failed run is retained in full as `profile_v1_degenerate.jsonl`,
`anchor_v1_degenerate.jsonl` and `analysis_v1_degenerate.json`. Nothing from it
enters any verdict. No cell, prime or curve was dropped.

## 2. Control IC0 could not be run on this host

`PROTOCOL.md` §2 asks for `cargo test --release --lib` on the instrumented
worktree. The test build of the crate is killed by the kernel for lack of
memory on this 4-vCPU, 15 GiB container, at `--release -j 2`, at
`--release -j 1` and in the dev profile; `tests.log` retains the failure.
IC0 is therefore recorded as **blocked, not passed**.

What stands in its place, and is stronger for this particular question, is
control IC3: the instrumented build reproduces, **to within 0.03% on every
quantity**, the Cantor and FastJ per-group-operation costs that
`research/rho_audit_rerun_B_20261229` measured at g = 3, p = 8209 on an
**uninstrumented** build - 218.9565 against 219.0211 multiplications (-0.030%)
and 4.99865 against 4.99880 inversions (-0.003%) for Cantor, 97.0549 against
97.0800 (-0.026%) and 1.00192 against 1.00172 (+0.019%) for FastJ.
[pcc:unverified] Only the **derived factor** agrees to three decimals: 2.51175
against 2.51182, both 2.512. [pcc:unverified] An added counter that changed the
arithmetic could not reproduce another build's counts to a part in three
thousand.

> **Correction, 2026-12-31 (repair round).** An earlier version of this
> paragraph said the reproduction was "to three decimals" and quoted the
> counts rounded to 219.0 / 5.00 / 97.1 / 1.003, which made the agreement look
> tighter than it is. Three decimals is true of the factor only; the counts
> agree to three significant figures, i.e. to 0.03%. The figures above are the
> unrounded ones from `analysis.json` (`anchor`, `IC3_recorded_g3_rerunB`).
> Nothing in the study turns on the difference: IC3 is scored **done** on
> either reading. IC1 (stage closure) also holds on all 108 rows with 0 violations.
[pcc:unverified]

## 3. The raw-row source set is wider than `P1/main`

`PROTOCOL.md` §§1 and 7 name `P1/main/*.jsonl`. Three of row 8's cells are not
there: g = 10, p = 11 and three curves of g = 6, p = 211 and g = 8, p = 31 are
in `P1/supp`, and erratum E3b's admitted-but-omitted curve 27 of g = 10, p = 11
is in `P4_followup/certs`. `analyze.py` reads
`P1/main` + `P1/supp` + `P4_followup/certs/g10_p11_c27_cert.jsonl`, which is the
source set of the erratum's own script `validation/g10p11_with_c27.py`, so the
reproduced cells are the **erratum-corrected** ones.

## 4. The soundness gate is read per prime

`PROTOCOL.md` §8 writes the gate against the single number 2.512, the genus-3
factor measured at p = 8209. The factor depends on p through `FastJ`'s
fallback rate (15.1% at p = 31 against 0.06% at p = 8209), so comparing the
bound at p = 31 with a factor measured at p = 8209 is not a comparison of like
with like. The gate is read per (g, p): the bound at a cell against the factor
measured at the same cell. The literal single-number reading is reported
beside it in `analysis.json` (`gate1_literal_2512`,
`gate1_reported_bound_vs_2512`).

## 5. Floor A is calibrated at g = 3, p = 8209

`PROTOCOL.md` §6 says Floor A is calibrated at genus 3 and does not pin the
prime. Both choices are computed and reported. p = 8209 is primary: it is the
prime at which `research/rho_audit_rerun_B_20261229` measured the lab's one
faster-law factor, and `FastJ`'s Cantor fallback there is 0.06% rather than
15.1%. [pcc:unverified] The choice does not change any per-cell verdict,
because the reported bound is `max(B_A, B_B)` and Floor B is the larger factor
at every cell. [pcc:unverified]

> **This section was materially incomplete, and is corrected in §13 below.**
> The sentence "the choice does not change any per-cell verdict" is true and
> was the only thing said here. What was not said is that the choice **is the
> difference between the frozen soundness gate passing and failing for
> Floor A**, that the calibration prime was picked after the freeze, and that
> under the other admissible choice a **measured** factor exceeds Floor A by
> 17%, which is a floor being violated. §13 states it. [pcc:unverified]

---

# Phase 2 (`PROTOCOL_PHASE2.md`, frozen 2026-12-31T02:14:57Z and
# 2026-12-31T02:37:45Z)

## 6. The freeze is in two parts

`FROZEN_PHASE2.sha256` part 1 hashes the preregistration (`PROTOCOL_PHASE2.md`,
`seeds_phase2.json`) and was written before the law was coded; part 2 hashes
the law, the harness, the analysis script, the launcher and the release binary
and was written after a 200-operation smoke run of the harness and before the
measurement run that feeds a verdict. The smoke run's output was not kept and
no verdict reads it; its only purpose was to see that the harness ran at all.
Phase 1's `PROTOCOL.md`, `seeds.json` and the file `FROZEN.sha256` itself are
byte-identical to their frozen state. **That is not the same as the phase-1
freeze verifying, and it does not.** `sha256sum -c FROZEN.sha256` fails on 5
of its 9 entries, by the design of the ADDENDUM-§1 repair. §12 below is the
full account; an earlier version of this paragraph stopped at the sentence
above and left the opposite impression.

## 7. The degenerate battery runs at every cell, not at three primes

`PROTOCOL_PHASE2.md` §2 asks for the degenerate battery at p in {11, 31, 8209}.
It was run at **every** (genus, prime, curve) combination of the grid instead,
48 of them, 28 cases each. [pcc:unverified] This is a superset of what was
frozen and no case was dropped.

## 8. Control C6 (`cargo test`) on the instrumented worktree

The module carries the frozen `#[test] nagao_is_cantor`. Phase 1 recorded
control IC0 as blocked on this host: the crate's lib-test build is killed by
the kernel for lack of memory. The attempt was repeated for phase 2 at
`--release -j 1 -- --test-threads 1` and failed the same way: the kernel killed
`rustc` at 13.9 GiB of anonymous memory and cargo exited 101 without running a
test. The log is `tests_phase2.log`. [pcc:unverified] C1 stands in its place and is the stronger check of
the two for this question: it runs the same comparison, at full grid scale,
on 960000 random pairs and 1344 degenerate cases rather than on the test's
few hundred. [pcc:unverified] C6 is recorded as blocked, not as passed.

## 9. The bound used in the repricing

`PROTOCOL_PHASE2.md` §5 reads `E(B)` at "phase 1's bound". Phase 1 reports two
calibrations of Floor A; the repricing here uses `calibrated_at_g3_p8209`, the
one phase 1 reports as primary (`ADDENDUM.md` §5). The other calibration is
lower at every cell, so using it would turn the one UNRESOLVED cell into
SURVIVES; the more conservative choice is reported. [pcc:unverified]

## 10. Two cells of the at-risk list are scored, three are not

`AUDIT.md` revision 6's row-8 at-risk list contains g7 p17, g8 p11 and
g10 p11, which are at or above rho once row 8's own errata are applied (1.19,
1.03, 1.03 as reproduced here). [pcc:unverified] `PROTOCOL_PHASE2.md` §5 says
g10 p11 is reported and not scored; the same treatment is applied to g7 p17
and g8 p11, which the protocol did not name because phase 1 had not yet
reproduced them as above rho. They are reported in `analysis_phase2.json` with
the trivial verdict the rule gives them and are excluded from the row verdict.

## 11. `REPORT.pdf` is now compiled from `REPORT.typ`

Phase 1 recorded that neither typst nor a LaTeX engine was available and
rendered `REPORT.pdf` from `analysis.json` with matplotlib (`report.py`). The
typst **Python package** is installed on this host, so the deliverable
`REPORT.typ` was written and `REPORT.pdf` is now compiled from it, covering
both phases and embedding both figures. `report.py` is retained; the earlier
rendering is superseded, not deleted from history.

---

# Repair round, 2026-12-31 (after an independent verifier REJECTED the study)

An independent verifier rejected this study on nine defects. Sections 12-18
below are the disclosure of what was changed in response, each with its reason
and its date. `PROTOCOL.md`, `PROTOCOL_PHASE2.md`, `seeds.json` and
`seeds_phase2.json` are **not** edited; `FROZEN.sha256` and
`FROZEN_PHASE2.sha256` are **not** edited, re-dated or made to pass. One
reported verdict word changes (§14) and the standing of one of the two floors
changes (§13); both changes are stated here and in `RESULTS.md`. All numbers
are `[pcc:unverified]`.

## 12. The phase-1 freeze does not verify, and why (verifier defect 4)

`sha256sum -c FROZEN.sha256` **FAILS on 5 of its 9 entries**: `analyze.py`,
`row8_cantor_profile.rs`, `row8_fast_anchor.rs` and the two phase-1 release
binaries. `PROTOCOL.md`, `seeds.json`, `instrument_row8.patch` and `launch.sh`
verify OK. `FROZEN_PHASE2.sha256` verifies in full, 8 of 8. [pcc:unverified]

This is a consequence of the repairs already disclosed in §§1, 3, 4 and 5, not
a new event: the two harness sources were rewritten and rebuilt under §1, and
`analyze.py` under §§3-5. What was wrong was the **reporting**. §6 above said
only that `PROTOCOL.md`, `seeds.json` and `FROZEN.sha256` are byte-identical,
which is true of those three files and invites the false conclusion that the
phase-1 freeze still checks out. It does not, and this study should have said
so in plain words from the start. It does now, here, in `RESULTS.md` §0 and in
the benchmarks entry.

**Which version produced the phase-1 numbers.** The post-freeze versions, the
ones now on disk. Stated plainly and with the evidence:

- `analysis.json` (sha256 `7fb0bd06...`), from which every phase-1 number in
  `RESULTS.md`, `REPORT.pdf` and the benchmarks entry is taken, is reproduced
  **byte-identically** by running the on-disk `analyze.py` (sha256
  `5a57c5cd...`) on the retained `profile.jsonl`, `anchor.jsonl` and the
  retained raw rows of row 8's own run. That was re-executed during this
  repair round. [pcc:unverified]
- The two on-disk release binaries match the digests recorded at
  `2026-12-31T02:05:17Z` in `sources_after_addendum.sha256`, which is after
  the §1 repair and after the measurement; their modification time (01:48) is
  the modification time of `profile.jsonl` and `anchor.jsonl`. The binaries
  are tied to the two `.jsonl` files by that manifest and that timestamp, not
  by re-execution: **the measurement was not re-run during this repair.**
- The output of the **frozen** versions is also retained in full, as
  `profile_v1_degenerate.jsonl`, `anchor_v1_degenerate.jsonl` and
  `analysis_v1_degenerate.json`. That is the run §1 discarded. No reported
  number comes from it.

So no phase-1 number is unattributed and none is unreproducible. What is lost
is the **frozen** text of `analyze.py`, `row8_cantor_profile.rs` and
`row8_fast_anchor.rs`: they were overwritten in place and never committed, so
the before/after diff cannot be shown, only the before/after digests and the
described effect of each change. That is a real weakness of this study's
record-keeping and it is recorded as one.

**What was done about it.** A new, clearly named manifest,
`MANIFEST_PHASE1_AS_RUN.sha256`, records the as-run versions, the frozen
digest each one replaced, and the reason for each change. It verifies 8 of 8.
[pcc:unverified]
`FROZEN.sha256` is left untouched: it is the record of what was frozen, and a
freeze manifest that is edited to pass is not a freeze manifest.

## 13. Floor A is NOT an upper bound, and the frozen soundness gate fails for it (verifier defects 1 and 2)

This is the substantive correction of this repair round. `RESULTS.md` §4 and
§5 and the phase-1 verdict presented Floor A as a floor. It is not one.

**Floor A is violated by a measurement under the other admissible
calibration.** `PROTOCOL.md` §6 pins the calibration to genus 3 and does not
pin the prime, so g3 p31 and g3 p8209 are both admissible; the choice of
p = 8209 was made **after** the freeze (§5 above). Under the g3 p31
calibration, `analysis.json` records
`soundness_gate.calibrated_at_g3_p31.gate1_g3_per_p['g3/p8209']` =
`{B_A: 2.155, measured: 2.512, ok: false}`: a **measured** factor exceeds
Floor A by 17%. [pcc:unverified] A quantity that a measurement exceeds is not
an upper bound. Floor A is a one-cell calibrated estimate whose value depends
on which cell it is calibrated at, and this study stops calling it a floor.

**The frozen gate 1 fails.** `PROTOCOL.md` §8 condition 1 is
`B_A(3) >= 2.512 and B_B(3) >= 2.512`, and §8 says that if either condition
fails, `RESULTS.md` reports the method as **unsound**, reports the failure,
and does not report the genus 6-10 numbers as a bound. Read literally, against
the frozen number 2.512, condition 1 **fails in both calibrations**: the
largest `B_A` at genus 3 is 2.51175 (the p = 8209 calibration at its own
calibration cell), which is below 2.512.
`analysis.json.soundness_gate.*.gate1_literal_2512` is `false` in both.
[pcc:unverified] Read per prime, the ADDENDUM-§4 re-reading, condition 1 fails
under the p = 31 calibration and passes under the p = 8209 one. So gate 1
passes for Floor A only under **two** post-freeze choices taken together: the
per-prime re-reading of §4 and the calibration prime of §5. Neither was
disclosed as load-bearing for the gate. Both are now.

**And where it passes, it is tautological.** Floor A is *defined* as FastJ's
measured cost per `(g+1)^2` at the calibration cell, so at that cell
`B_A` equals the measured factor identically: both sides of the comparison in
`analysis.json` are `2.511746773456695`, and `ok: true` holds by
construction. Gate 1 therefore carries no information about Floor A at all.
[pcc:unverified]

**What the bound then supports.** Floor B, and only Floor B.

- Floor B does not depend on the calibration, and nothing measured violates
  it: `B_B(3)` is 3.70 at p = 31 and 3.95 at p = 8209 against measured factors
  of 2.05 and 2.51; the largest `F_measured / B` anywhere in phase 2 is 0.58.
  [pcc:unverified] It passes gate 1 on the literal reading and on the
  per-prime reading, in both calibrations, and passes gate 2 out of sample at
  genus 4 (4.17 against a measured 2.313). [pcc:unverified]
- **Every reported `B` in this study is Floor B.** `B = max(B_A, B_B)` equals
  `B_B` at all 16 cells, in both calibrations, verified directly in
  `analysis.json`. [pcc:unverified] So no reported `B`, no `E(B)`, and no
  per-cell verdict in either phase changes when Floor A is withdrawn as a
  floor. What changes is what may be *said* about them.
- The honest reading of `PROTOCOL.md` §8 is therefore: **the two-floor method
  as frozen is unsound**, because one of its two floors fails the gate the
  protocol froze for it. The genus 6-10 numbers are not reported as "the
  bound" of the frozen method. They are reported as a **Floor-B-only
  accounting ceiling**, which is a post-freeze reading, numerically identical
  to what was already reported, and which does clear both gate conditions on
  its own.

**The structural weakness this leaves, stated.** The floor that actually sets
the ceiling, Floor B, is the one the out-of-sample check barely constrains:
at genus 4 it has 80% slack (4.17 against 2.313 measured). The floor that the
check binds tightly, Floor A at 20% slack (2.767 against 2.313), is the one
now withdrawn. The single genuine out-of-sample constraint on the reported
ceiling is one point with 80% slack. [pcc:unverified]

**Reassurance withdrawn.** `RESULTS.md`'s phase-1 verdict said of the two
knife-edge cells that "against the floor calibrated on the lab's one measured
faster law they are 0.807 and 0.842, both clearly below 1". Those are
`E(B_A)` under the p = 8209 calibration, i.e. readings at the quantity now
shown to be violable; under the p = 31 calibration the same readings are 0.730
and 0.765. [pcc:unverified] The sentence is removed, not restated with a
caveat: a reassurance drawn from a violated floor is not a weaker
reassurance, it is not one.

## 14. The frozen row-level word for phase 1 is "still open" (verifier defect 3)

`PROTOCOL.md` §7 freezes the row verdict as **"still open"** whenever at least
one cell returns "can still flip", and §10 says that if the row returns still
open, writing and measuring the law is phase 2. g6 p31 returns "can still
flip" (`E(B) = 1.010`). [pcc:unverified] `RESULTS.md` never used the frozen
word: its phase-1 heading read "Row 8 is ROBUST at every at-risk cell but one"
and its phase-1 recommendation read "do not write a faster group law for
row 8", which is the opposite of what the frozen rule prescribes for that
outcome. The process recovered - phase 2 wrote the law anyway - but the prose
reported a conclusion the frozen rule does not license.

`RESULTS.md` §0 and §8 and `benchmarks/20261231-rho-audit-row8/README.md` now
use the frozen word: **phase 1's row verdict is "still open", naming g6 p31**,
and the phase-1 recommendation is the one §7 and §10 prescribe, to write and
measure the law at that genus. The per-cell verdicts are unchanged.

## 15. The pair counts behind each cell's `E` are now reported (verifier defect 5)

`E` and `E(B)` are geometric means over the (curve, seed) pairs retained for
the cell, and the counts are very unequal: **2 pairs** at g8 p31, **4** at
g6 p53 and g6 p211, **6** at every other cell. [pcc:unverified] They were in
`analysis.json` (`recorded_cells.*.pairs`) but in no table, so a 2-pair cell
was printed beside a 6-pair cell with four significant figures and no sign of
the difference. An `n` column is added to `RESULTS.md` §6. No verdict turns on
it: the thin cells are the far-from-1 ones (`E(B)` 0.073 to 0.345), and the
two knife-edge cells both rest on 6 pairs.

## 16. The reduction-loop residual is per operation, not per fast-path operation (verifier defect 6)

Phase 2's "the law still runs 1.6-2.7 reduction iterations per operation",
used as the evidence against Floor B's credit for deleting the reduction loop,
divides `reduce_iters` by **all** operations, Cantor fallbacks included, and
fallbacks never increment that counter. Per **fast-path** operation the
residual is 2.01-2.10 at g = 6, 3.06-3.19 at g = 7, 3.20-3.65 at g = 8 and
4.89-5.08 at g = 10. [pcc:unverified] The direction is conservative - the
true residual is larger, so the argument against Floor B's credit is stronger
than stated - but the figure did not mean what the sentence said.
`RESULTS.md` §13, `REPORT.typ` and the session log now give both readings.

## 17. `REPORT.typ` is hashed, and a final manifest covers both (verifier defect 7)

`sources_phase2_final.sha256` hashed `REPORT.pdf` but not `REPORT.typ`, the
source it is compiled from, so the manifest did not pin the document the PDF
is generated from. `REPORT.typ` was edited in this repair round and
`REPORT.pdf` recompiled from it with the `typst` Python package;
`MANIFEST_FINAL.sha256` hashes **both**, and every other study file, and
supersedes `sources_phase2_final.sha256`.

## 18. The session log's placeholder timestamp (verifier defect 8)

The second entry of `docs/session-logs/2026-12-31.md` was headed
`## 03:0x UTC`, a placeholder. It is replaced by
`## 2026-12-31T02:57:02Z`, the modification time of the log file when that
entry was appended, which is the best-evidenced time available; no entry text
is changed. A third entry records this repair round.

## 19. `report.py` retracted and made non-destructive (2026-12-31, re-verification)

The re-verification found that `report.py`, the phase-1 PDF generator, still contained the
pre-repair verdict text and still wrote to `REPORT.pdf`. Running it would have overwritten the
repaired report with retracted conclusions: "Row 8 is ROBUST at every at-risk cell but one", the
recommendation not to write a faster group law, the withdrawn Floor A figures (0.842 / 0.807 and
the 2.767 out-of-sample bound) and the "to three decimals" IC3 wording. [pcc:unverified]

The script's text is kept as the record of what was written. What changed: a retraction header
naming each retracted statement, a retraction banner stamped on the rendered page, and the output
path moved to `REPORT_phase1_superseded.pdf`. Running it now leaves `REPORT.pdf` byte-identical,
which was checked by md5 before and after. [pcc:unverified]

## 20. g3 p31 denominator mismatch, corrected in prose (2026-12-31, re-verification)

`analyze_phase2.py` divides the Cantor arm by `cantor_calls` and the NagaoJ arm by
`ops_requested`. These differ only for operations where an operand is the identity, and g3 p31 is
the only cell in the grid with such operations in the NagaoJ arm (570 of 60000, curve seed 64).
Its measured factor is overstated by 1.0%: matched, NagaoJ is 131.85 and `F` is 1.941 against the
reported 130.6 and 1.959. [pcc:unverified] g3 p31 is an anchor cell, not an at-risk cell; no
verdict moves and control C3 is unaffected. The row is left as run and the correction recorded in
`RESULTS.md` section 11 rather than made by a selective re-run.
