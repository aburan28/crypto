# ADDENDUM — 2026-12-29, extended 2026-12-30

Changes made after `FROZEN.sha256` was written
(2026-12-29T05:39:42Z). `PROTOCOL.md` and `seeds.json` are unchanged; their
sha256 in `FROZEN.sha256` still verify.

## 1. Test-only compile fix in `src/cryptanalysis/genus_ladder.rs`

**What.** One line of the new unit test
`group_law_fast_is_an_identity_on_steps_and_answers_g3` used
`IcResult::la_mul`, which does not exist (the field is `IcResult::la: Nat`).
It was changed to `ic_c.la.mul == ic_f.la.mul` and a second assertion
`ic_c.rel.mul == ic_f.rel.mul` was added.

**Why.** The crate's test target did not compile
(`error[E0609]: no field la_mul on type genus_ladder::IcResult`). The error
was inside `#[cfg(test)]` only, so the measurement binary built before the
freeze is unaffected.

**Effect on the measurement.** None. The binary used for every measured cell
is the one whose sha256 is in `binaries.sha256`, built from the working tree
at the freeze, and it contains no test code. The sha256 of
`src/cryptanalysis/genus_ladder.rs` recorded in `FROZEN.sha256`
(`3cb7359...`) is therefore the pre-fix hash; the post-fix hash is in
`sources_after_addendum.sha256`.

## 2. Analysis script added after the freeze

`analyze.py` (steps 2-3) was written after `FROZEN.sha256`, which lists only
the scripts that existed at freeze time (`launch.sh`, `identity_check.py`,
`reprice.py`). It implements §8 of the frozen protocol and nothing else; its
sha256 is in `sources_after_addendum.sha256`.

## 3. Controls IC2 and NEG were not obtained: the lib-test crate will not build here

**What.** PROTOCOL.md §6 puts `cargo test --release` (controls IC2 and NEG) at
the head of phase 0. **It never ran.** The two tests exist in
`src/cryptanalysis/genus_ladder.rs` but were not executed, so this study carries
no evidence about them either way.

**Why.** Three attempts, all ended by the kernel killing `rustc` for lack of
memory while compiling the `crypto` lib-test crate on this shared container:

1. default jobs — OOM;
2. `CARGO_PROFILE_RELEASE_CODEGEN_UNITS=32`, `LTO=false`, `-j1` — this lowered
   the peak but invalidated the dependency cache and started rebuilding every
   crate from scratch, so it was stopped by pid rather than spend the budget on
   a dependency rebuild;
3. original profile, `-j1`, reusing the cached dependencies — OOM again on
   `crypto_lib` itself.

The retained `phase0_test.log` is attempt 3. It ends in
`error: could not compile crypto (lib test)` with **zero `error[Exxxx]`
diagnostics**, which is the signature of a kill, not of a compile error. The
earlier test-only fix of §1 above was therefore never confirmed by a build; it
is a one-line change inside `#[cfg(test)]` and remains unverified.

**Effect on the measurement.** None on the measured numbers: the test target is
`#[cfg(test)]` code that is not in the measurement binary
(`binaries.sha256`), and the measured phases were run first and are unaffected.

**Effect on the controls.** Real, and it is not papered over. IC2 duplicated in
the crate what control IC1 demonstrates directly on the measured runs, and IC1
did run, before phases 1-3, with 0 mismatches on 24 pairs — so the identity
property is still evidenced. **NEG (the genus-2 no-op negative control) is not
covered by IC1 and is simply missing from this study.** Nothing here shows that
`--group-law fast` is inert at genus 2. Obtaining IC2 and NEG on a host with
more memory is a named follow-up.

## 4. Defect found after the freeze: the IC arm does not report `trivial_ops`

> **Superseded 2026-12-30 by §8.** The diagnosis below is **wrong** on the
> cause, on the mechanism and on the named fix, and it wrongly calls the gap a
> reporting omission rather than a mispricing. It is kept verbatim as the
> record of what was claimed; §8 states what is actually the case, and the
> numbers it changes.

**What.** Control IC3 (prediction P2, tally closure) fails on the index-calculus
arm: `fast_ops + fallback_ops + trivial_ops` is short of `group_ops` by 46-59
operations out of about 45,000 on all 12 IC pairs. The rho arm closes exactly on
all 12 of its pairs. The cause is in `src/cryptanalysis/genus_ladder.rs`: the IC
path assigns only `(res.fast_ops, res.fallback_ops) = (t.fast_ops,
t.fallback_ops)`, while the rho path assigns `fast_ops`, `fallback_ops` **and**
`trivial_ops`. Emitted IC rows therefore always carry `trivial_ops = 0`.

**Why it was not fixed here.** The protocol and the measurement binary were
frozen and phases 0-3 were already running against that binary. Changing the
source mid-study would have invalidated `binaries.sha256`.

**Effect on the measurement.** None on price. `fast_field_work` sums
`fast_mul + fallback_mul` and `fast_inv + fallback_inv` only, so operations on
the trivial path contribute no field work and enter no FPM figure. The omission
can only under-report IC group operations, which biases against the reversal
this study reports, so the verdict is conservative with respect to it. The fix
(one assignment, plus extending the assertion in
`group_law_fast_is_an_identity_on_steps_and_answers_g3`) is left as a named
follow-up.

## 5. Files written after the freeze

`figure.py`, `figure.svg`, `figure.png`, `RESULTS.md`, `REPORT.typ`,
`REPORT.pdf`, `binaries.sha256` and `sources_after_addendum.sha256`. None of
them is an input to any measurement; `binaries.sha256` records the sha256 of the
binary that produced every measured cell.

---

# Post-freeze changes of 2026-12-30 (repair after an independent rejection)

An independent verifier rejected this study and filed six defects. Everything
below is a change made in response, on 2026-12-30. `PROTOCOL.md` and
`seeds.json` are untouched; their sha256 in `FROZEN.sha256` still verify.
**No measurement was rerun and no new measurement was taken:** every repaired
number comes from the same retained raw jsonl of 2026-12-29, re-analysed.
No trial was dropped, added or re-ordered.

## 6. The bootstrap stream keys were not reproducible (defect 1) — FIXED

**What.** `reprice.py` keyed each cell's bootstrap stream as
`SEED + hash(("a", p, band)) % 10**6` and `analyze.py` as
`SEED + abs(hash((name, p, band))) % 10**6`. Python's builtin `hash()` over a
tuple containing a string is salted per process (`PYTHONHASHSEED`), so the
stream, and therefore **every 95% interval endpoint reported on 2026-12-29**,
was not reproducible, while `seeds.json` declares
`prng.analysis_bootstrap.seed = 20261229` as the frozen stream. The point
ratios and all A/A intervals (keyed `SEED + 7 + p`, no string) were unaffected.

**Why it is a real defect.** A reader rerunning the frozen script on the
untouched raw data gets different endpoints. The verdict rests on an interval
lying entirely above 1, so the endpoints are load-bearing.

**Fix.** Both scripts now derive the per-cell offset from SHA-256 of the cell
label: `SEED + int.from_bytes(sha256(f"{name}|{p}|{band}").digest()[:4]) %
10**6`, a documented function of the manifest's single declared seed 20261229.
`reprice.json` and `analysis.json` are now byte-identical across
`PYTHONHASHSEED=1` and `PYTHONHASHSEED=2`
(sha256 `076cba4381d95d7ea5cfb60dd0e7c3d14865d5573f63f24d2e59bdcbfe9eb1cc` and
`f2859ebf5c6c0d7dba2a9d142c2e403fd30b63cddc26be4ad3ac6e77682ff1ae`).

**What it changes.** Interval endpoints only, in the third decimal. The
decisive cell, step-1 reading (c) at p = 32771, FPM_mid, moves from
**1.651 [1.213, 2.447]** to **1.651 [1.213, 2.450]**. The pre-repair outputs
are retained as `reprice_before_repair.json` and `analysis_before_repair.json`;
`RESULTS.md` §4 prints both columns.

## 7. The fast-law cost at the decision prime was substituted (defect 3) — FIXED by measuring at p = 32771

**What.** `PROTOCOL.md` §6 says the fast law's per-group-operation cost comes
"from phase 0's `R_fast` runs". Phase 0 ran only at p = 8209 and 16411
(`seeds.json`, `phases.phase0_identity_control.primes`), so at the decision
prime `reprice.py` fell through to the **mean of the two phase-0 primes**,
97.0663 M and 1.0013 I. That substitution was in the script's comment and
nowhere in `PROTOCOL.md`, `RESULTS.md`, `ADDENDUM.md` or `REPORT.typ`. It is a
real undisclosed substitution in the cell the verdict is read from.

**Fix.** The fast law's cost **at p = 32771** is measured, in situ, from this
study's own 60 retained `phase2_R_fast_32771` runs:
**97.0341 M and 1.0004 I per group operation** (`cantor_mul / group_ops`,
`cantor_inv / group_ops`, which under the fast law hold fast path plus
fallback — the same estimator `PROTOCOL.md` §6 names). `reprice.py` now uses
the in-situ value whenever phase 0 lacks the prime, and records the source of
each cell's cost in `reprice.json` (`per_group_op.fast_source`). p = 8209 and
16411 keep their phase-0 values, as frozen.

**What it changes.** Step-1 reading (c) at p = 32771:
FPM_mid 1.6507 -> **1.6513**, FPM_low 0.4580 -> **0.4581**,
FPM_high 1.4046 -> **1.4052**. No verdict moves.

## 8. The IC3 / P2 tally-closure gap is a mispricing, not a reporting omission (defect 2) — DIAGNOSIS CORRECTED, PRICING FIXED

**What was claimed** (§4 above, `RESULTS.md` §5 IC3, `REPORT.typ` §4): the IC
path copies only `(res.fast_ops, res.fallback_ops)` and never `t.trivial_ops`,
so emitted IC rows carry `trivial_ops = 0`; the gap is a reporting omission
that can only under-count IC group operations, with no field work attached.

**What is actually the case.** All three parts of that are wrong.

1. `IcResult` in `src/cryptanalysis/genus_ladder.rs` has **no `trivial_ops`
   field at all** (it declares `fast_ops` at L1553 and `fallback_ops` at
   L1556, and nothing else), and `src/bin/genus_ladder.rs` never emits a
   `trivial_ops` key for the IC arm. The 0 in the closure check comes from
   `identity_check.py`'s `b.get('trivial_ops', 0)`. The named "one
   assignment" fix does not exist.
2. The shortfall equals **`verify_ops` exactly**, on all 12 IC pairs:
   46, 46, 52, 52, 59, 59, 58, 58, 58, 58, 52, 52 against `verify_ops`
   46, 46, 52, 52, 59, 59, 58, 58, 58, 58, 52, 52.
3. The cause is the `certify` closure near L2293, which calls
   `curve.mul(ops, inst.g, t)` **directly** instead of the law-routed group
   operation. Those group operations never reach `FastJ`, so they are absent
   from its tally (hence the closure gap) **and** their Cantor field work is
   absent from `fast_field_work(fj)`, which is all `res.cantor_mul` holds
   under the fast law. The Cantor arm counts the same work in
   `curve.fmul() - fm0`. The two arms are therefore priced **asymmetrically**:
   it is a mispricing, not a bookkeeping gap, and "trivial operations do no
   field work" is not the mechanism.

**Fix.** Both analyses now price the verification group operations at the
Cantor per-group-operation cost in **both** arms. `reprice.py`'s fast IC model
becomes `(group_ops - verify_ops) * (m_fast + I*i_fast) + verify_ops *
(m_cantor + I*i_cantor) + rel_mul + kappa*la_mul`; `analyze.py` adds
`verify_ops * (m_cantor + I*i_cantor)` to each fast-law IC run's FPM, with
`(m_cantor, i_cantor)` measured on that prime's own `phase2_R_cantor` runs.
The Cantor arm is unchanged, because it already counted this work.

**What it changes.** Very little, and it *raises* the IC side, i.e. it moves
*towards* the reversal, not away from it. Measured reading (c), FPM_mid:
1.4691 -> **1.4694** (8209), 2.2808 -> **2.2810** (16411),
1.5425 -> **1.5425** (32771) — 0.003-0.02% of IC FPM. Step-1 reading (c) at
p = 32771, FPM_mid: 1.6513 -> **1.6514**. No verdict moves. The closure check
itself still does not close, because the instrument emits no counter for
these operations; that is now stated as what it is.

**Follow-up (restated correctly).** Route `certify` through the same
`CountedGroup` the walk uses, so verification group operations and their field
work land in `FastJ`'s tally; or, failing that, emit `verify_ops`' field work
as its own counter. The previously named one-line `trivial_ops` assignment
would have fixed nothing.

## 9. Bench-record provenance does not resolve (defect 4) — DISCLOSED, NOT REWRITTEN

`benchmarks/records/20261127T0609Z-rho-audit-rerun-genus3-fastlaw-row5.json`
carries `"commit": "c1062429d088100ccec13c87fd8818636f1af822"`, which is not an
object in this repository (`git cat-file -t` returns `bad object`), and
`"branch": "claude/rho-audit-reruns-20261127"` rather than the working branch
`claude/rho-audit-reruns-20261229`. Both fields were written when the record
was created (`created_utc = 2026-11-27T06:09:39Z`), before this study existed.
They are the provenance fields of the record this study's raw data lands in,
and nothing disclosed that they point at a commit that cannot be resolved here.

The fields are **not** edited: back-dating a record's provenance to make it
resolve would be worse than the defect. The authoritative provenance of this
study is `FROZEN.sha256` (`source_commit = 033373af500b58c6e9df5af56b914defc445177e`,
`branch = claude/rho-audit-reruns-20261229`, working tree dirty, per-file
sha256 listed) and `binaries.sha256`. The record's `commit` and `branch` fields
are to be read as stale and are not evidence of anything about this run.

## 10. Undisclosed panel reduction: the `a` arm (defect 5) — DISCLOSED

`AUDIT.md` step 5, Plan B, command 3 (L474) asks for `--arms ac`; this study
ran `--arms c` only, as `seeds.json` (`phases.phase3_ic.arms`) and
`PROTOCOL.md` §2 record, but `PROTOCOL.md` §7's table of cells dropped for the
time budget lists only `--seeds 80` and `--sge 4,3`, so the dropped single
large-prime (`a`) arm was not among the disclosed deviations. It is harmless
for a row about the 2LP+prefilter arm, which is the `c` arm, but it is a
deviation and is now listed in `RESULTS.md` §7.

## 11. Verdict vocabulary in the headline (defect 6) — REWORDED

`RESULTS.md` and `REPORT.typ` applied the frozen decision word SURVIVES at
FPM_low, a band point `PROTOCOL.md` §9 does not read (the frozen rule reads
FPM_mid at p = 32771 only). Both qualified it in the next sentence, so this
was presentational, but a skimmed headline showed two verdicts where the
frozen rule yields one. The headline now states the single frozen verdict and
reports the FPM_low reading as a band-sensitivity reading, without the frozen
decision word.

## 12. Files changed on 2026-12-30

`reprice.py`, `analyze.py` (fixes 6-8), `reprice.json`, `analysis.json`,
`figure.svg`, `figure.png` (regenerated from them), `RESULTS.md`, `REPORT.typ`,
`REPORT.pdf`, this file, and `sources_after_addendum.sha256`. The pre-repair
analyses are retained unmodified as `reprice_before_repair.json` and
`analysis_before_repair.json`. No `.jsonl`, no `launch.sh`, no
`identity_check.py`, no binary and no raw datum was touched.
