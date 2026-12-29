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
