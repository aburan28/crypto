# LEAD-MORE-randomized-relation-check

## Lead record

- **Family**: verification/filter engineering.
- **Disposition**: `proposed_unrun`; medium risk; `[pcc:unverified]`.
- **Title**: Freivalds/Schwartz–Zippel filters with deterministic final relation checks.
- **Repository distinction**: this is a bounded-error component filter, not a
  new relation source.  It tests whether exact verification work can be reduced
  without weakening final correctness.

## Mechanism and hypothesis

Randomized algebraic identities can reject incorrect matrix or polynomial
candidates cheaply.  Freivalds uses random vectors for matrix identities;
Schwartz–Zippel bounds false acceptance of a nonzero degree-`d` polynomial by
`d/|S|` for a uniform sample from `S`.

The candidate uses these tests only as filters.  Every accepted relation and
every final scalar receives deterministic curve-arithmetic verification.  The
lead is positive only if filtering plus fallback reduces total cost.

## Frozen experiment

1. Identify the exact incumbent verification identities and their degrees in a
   frozen native relation pipeline.  Record which checks are matrix, univariate
   or multivariate.
2. Implement random filters with frozen independent streams and explicit sample
   sets.  Compute the false-acceptance bound and required repetitions before
   outcomes; use extension fields only if their full cost is charged.
3. Run exact-only and filtered arms on identical valid, invalid and adversarial
   candidates.  Count filter evaluations, false accepts, false rejects, exact
   fallbacks and final deterministic checks.
4. Include planted unequal polynomials and unequal matrix products, including
   cases vanishing on all of a too-small naive sample set.
5. Measure total field/native operations and memory.  Any wall comparison uses
   the common isolation and A/B rules.

## Decision conditions

- **Positive**: total candidate/baseline cost is at most 0.90 on the frozen
  panel and holdouts, observed false acceptance is consistent with the frozen
  bound, and zero outputs lack deterministic final verification.
- **Negative for this protocol**: collisions or filter overhead erase the
  saving across the panel.
- **Obstructed**: degree/field size forces enough repetitions or extension
  arithmetic to exceed exact-only verification.
- **Inconclusive**: planted invalid controls are accepted deterministically or
  the sampled error bound cannot be evaluated.

## What this cannot establish

This is engineering, not an algorithmic advance in ECDLP.  Randomized filters
cannot replace the independent deterministic correctness evidence required for
a final result.
