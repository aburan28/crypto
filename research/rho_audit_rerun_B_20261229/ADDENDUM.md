# ADDENDUM — 2026-12-29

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
