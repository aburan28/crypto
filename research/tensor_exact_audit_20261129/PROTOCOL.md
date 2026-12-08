# Exact crossing audit protocol — 2026-11-29

## Question and boundary

Check the integral row and column factorizations used by `docs/leads/2026-11-18/novel-decomposition-oracle/EXACT.md` on bounded crossing strings. This checks an algebraic input to the tensor recurrence. It does not certify the recurrence, the SAT theorem, or an ECDLP solver. [pcc:unverified]

## Frozen check

- Source: `native/crossing.rs`, compiled with the workspace stable `rustc` using `-O` and copied to an immutable local qualifier before execution. Record source and binary SHA-256 before the call, then a separate post-call record.
- Lengths: 1, 2, 3 bits; all `j=0..length`; exact signed `i64` entries. These are the same finite sizes as the earlier `EXACT.md` check, but the source is separate.
- For each length, enumerate all row/column assignment pairs. Form `T_j=[z^j](I+z(F-I))^⊗length` directly by coefficient recurrence. Form `T_j B^⊗length` and `(B^-1)^⊗length` independently for each flattening. Keep the columns whose basis words contain at least `j` final symbols (row) or `length-j` (column). Multiply the retained factors and compare entrywise with `T_j`. Check the sum over `j` against the direct crossing predicate.
- Baseline/control: direct `T_j` and crossing predicate, without using the factor matrices. A wrong retained-index threshold must be rejected by the same comparison; run one deliberate mutation control.
- Success: zero mismatches on both flattenings and the direct crossing checks; print tested entry counts and retained widths. Any mismatch is a negative result and must be preserved.
- Resource limit: <=1 minute and <100 MiB for length <=3. No performance claim or external target.

## Paper-level obligations

Independently trace the grouping bound, recursion constants, encoding size and signed witness reduction against the pinned Anthropic ETH paper and Bochum ECDLP paper. State which implications are independently derived, which are bounded checks, and which remain paper-level assumptions. The research KB wrapper is unavailable (exit 127); the pinned PDFs and repository notes are the source fallback.
