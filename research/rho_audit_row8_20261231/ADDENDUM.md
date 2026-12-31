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
control IC3: the instrumented build reproduces, to three decimals, the Cantor
and FastJ per-group-operation costs that `research/rho_audit_rerun_B_20261229`
measured at g = 3, p = 8209 on an **uninstrumented** build - 219.0 against
219.021 multiplications and 5.00 against 4.9988 inversions for Cantor, 97.1
against 97.08 and 1.003 against 1.0017 for FastJ. [pcc:unverified] An added
counter that changed the arithmetic could not reproduce another build's counts
exactly. IC1 (stage closure) also holds on all 108 rows with 0 violations.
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
Phase 1's `PROTOCOL.md`, `seeds.json` and `FROZEN.sha256` are byte-identical
to their frozen state.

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
