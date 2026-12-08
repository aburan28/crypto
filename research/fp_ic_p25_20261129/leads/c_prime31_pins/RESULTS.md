# Lead (c): prime31 graph crate pinned closure (2026-11-29) [pcc:unverified]

Decision: extracted ranges changed: glv_invariant_base.rs range 2 (root finder) was rewritten with a field-operation observer and caller-owned output; pins left alone. (prime_fast.rs extracted ranges are byte-identical.)

Method: `extract_ranges.py` parses the start/end anchors from f4-source/build.rs, applies the build script's selection (unique anchors, bytes [start, end)) to the pinned and current version of each file and diffs. Output: `extract_ranges.out`. History was already present in /home/user/crypto (grafted, 3494 commits); no deepen was needed.

## src/cryptanalysis/glv_invariant_base.rs (2 ranges)
- Pinned hash 32c38ce6... = newest commit 442dd3e7ea (2026-11-23, merge of #5037).
- Changing commits (all 2026-11-27): 192dd5f234 "Integrate adaptive Rust root extraction in F4 and PKM" (merged by #5283), 9e93d085f1 "Route scalar and root field work through call token" and 3b86434381 "Track root result allocation lifetimes" (both in #5274, merge 7201056fa3; 4b0ab2a393 is an intermediate merge). Current hash 7d68d79c... (HEAD 3862263f05).
- Range 1 (mulm/addm/subm/negm): byte-identical (369 bytes).
- Range 2 (polynomial helpers and root extraction, 5688 -> 11688 bytes): DIFFERENT. Semantic difference:
  - poly_mul/poly_rem/poly_gcd/poly_powmod replaced by `*_observed` generics taking a fallible `observe(RootFieldOperation)` callback invoked before every mul/add/sub/inv; the old `muls: &mut u64` counter is now derived by the observer (counts only Multiplication events), so the counts differ (old code added bulk counts such as dm+1 or a.len(), new code one per mulm, and adds additions/inversions as separate events).
  - poly_powmod now checks the deadline on every exponent bit (new `Option` return), not only at the stack loop.
  - poly_roots_fp_until becomes a wrapper over new pub(crate) `poly_roots_fp_observed_until` / `poly_roots_fp_observed_into_until`, with a new `RootOutput` trait (caller-owned result storage) and a new pub(crate) `RootFieldOperation` enum; p = 2 and degree-1 branches now route through the observer.
  - Old `poly_mul` kept only under #[cfg(test)].
  - The root-finding algorithm (x^p - x gcd, random splitting with seed ^ 0x524F4F54) is the same, but the selected source text, its public/pub(crate) items, and the multiplication counts are not.
- Consequence: the extracted bytes feed the build's counter accounting and a new `pub(crate)` surface; unlike the semaev/ic_boundary cases in build.rs comments, this is not formatting or test-only. Not a pin-only update.

## src/cryptanalysis/prime_fast.rs (3 ranges)
- Pinned hash 0aaac6ea... = newest commit 1c6a3bfe94 (2026-11-24, rustfmt, part of #5145; earlier 1cbfcd656b has a different hash).
- Changing commit: c4834650f5 "Integrate identity-aware factor-base counts and matched support controls" (2026-11-25; branch of #5153, merge 3f44c23b81, reached main via #5154 merge 324e432995). Current hash 6a9dc015...
- Ranges 1, 2, 3: byte-identical (14765, 420, 10092 bytes). The change lies outside the selected ranges.
- On its own this file's pin could be updated to 6a9dc015b155... (full hash: `sha256sum src/cryptanalysis/prime_fast.rs`), but the build still fails on glv_invariant_base.rs, so no pin move is proposed this round.

## Step 4
Not done: precondition (every extracted range identical) fails. No scratch build, no PROPOSED_PINS.diff, no edit to build.rs or any tracked file. Recorded 10987751 / 987654321 not re-checked.

## Next
Reviewing the new root-finder range (it changes counter semantics) is a separate task; the graph crate would need its closure review against the observed API, or a pin to the old commit's source via a vendored copy.
