# Prime-field smoothness representations: third lead batch

**Date**: 2026-12-09
**Umbrella PR**: https://github.com/isogeny-labs/crypto/pull/7585
**Status**: 12 proposals, all `designed, not run`, `[pcc:unverified]`.

## Objective

Find a representation of elliptic-curve points or relations that makes a
factor-base decomposition cheaper to obtain.  Following
`research/smoothness_fp_20261205/NOTE.md`, smoothness means a smooth set
`D subseteq E(F_p)` plus a cheap section into a free relation module.  A new
coordinate label without such a section is not a positive result.

The three representation leads in this batch change the algebraic system:
dual-tangent concurrency, coefficient-space split-cubic factorization, and
higher-order local jets.  `MATHEMATICS.md` gives their formulas and the
obstructions that any positive claim must overcome.  The remaining nine leads
test complementary proof, solver, evaluation and table mechanisms.

## Inventory

| ID | Proposed mechanism | Matched reference |
|---|---|---|
| `LEAD-SMOOTH-dual-tangent-selector` | Tangent-line coordinates and concurrency selectors | Original Semaev system on the same base |
| `LEAD-SMOOTH-split-cubic-coefficients` | Line coefficients and split-cubic compatibility | Semaev elimination and line enumeration |
| `LEAD-SMOOTH-higher-order-jets` | Truncated local addition on jet strata | Affine/chord solver without jets |
| `LEAD-SMOOTH-drat-frat-refutation` | Independently checkable absent-query proofs | Uncertified SAT/CDCL absence |
| `LEAD-SMOOTH-maxsat-partial-relations` | Soft-constraint residuals repaired into exact relations | All-or-nothing SAT and random residuals |
| `LEAD-SMOOTH-groebner-walk` | Gröbner-fan conversion from DRL to lex | Dense/sparse FGLM and direct lex |
| `LEAD-SMOOTH-witness-slices` | Exact finite-field witness slices for Semaev components | Full polynomial solve at every target |
| `LEAD-SMOOTH-additive-fft-screen` | Structured multipoint evaluation of relation predicates | Point-by-point predicate evaluation |
| `LEAD-SMOOTH-zeta-subset-tables` | Zeta/Möbius transforms for subset-conditioned sum tables | Direct subset enumeration |
| `LEAD-SMOOTH-lsh-pair-filter` | Locality-sensitive candidate generation with exact checks | Uniform pair-table probes |
| `LEAD-SMOOTH-mus-base-reduction` | Minimal unsatisfiable subsets guiding base/query reduction | Full-base CDCL on every query |
| `LEAD-SMOOTH-carry-interval-propagation` | Certified carry/digit interval pruning before SAT/F4 | Solver without abstract propagation |

## Common contract

1. Use public synthetic curves only.  Start at `p = 13, 31, 127` for algebraic
   smoke checks, then use the known Mersenne primes `2^13-1`, `2^17-1`,
   `2^19-1` and `2^31-1` for growing-size comparisons.  Record curve identity,
   group order, prime-order subgroup and generator using the repository's
   native tooling.
2. Freeze every random stream before outcomes under
   `SHA256("prime-field-smoothness-leads-20261209/<lead>/<stream>/v1")`.
   Tune only on development seeds and use fresh holdouts.
3. Targets enter solely by curve coordinates.  Known-scalar fixture generation
   is excluded from the online interval.  Recompute every relation with curve
   arithmetic and check every completed recovery by `[k]G = Q`.
4. Compare identical inputs and the same component interval.  Charge setup,
   encoding, failed queries, solver work, recovery, linear algebra, descent and
   verification.  Cold one-target cost is primary; amortized work names its
   target count.
5. Report counted group/field/native operations and memory under the
   repository's `w = 0, 0.1, 1` GAE band.  Wall time is secondary and requires
   isolated paired A/B measurement.
6. Include a matched random null, an A/A baseline and a planted positive
   control.  Preserve failures and timeouts.  A failed control makes the
   affected verdict inconclusive.
7. Execution uses native Rust or an existing native backend.  No Python
   research or benchmark path is introduced.

## Closure vocabulary

- **Positive**: the lead's structural gate passes, exact answers agree with the
  reference, and fully charged candidate/reference cost is at most `0.90` on
  at least three consecutive development sizes and fresh holdouts.
- **Negative for this protocol**: the structural gate fails or no gain exceeds
  A/A across the frozen panel.  This is not a universal nonexistence proof.
- **Obstructed**: the mechanism works but setup, memory, query, recovery or
  verification exceeds its named budget.
- **Inconclusive**: controls fail, the encoding is inequivalent, or the frozen
  comparison cannot complete.

A complete ECDLP or matched-rho claim requires a separate execution protocol,
independent replay and the repository's validation/dashboard gates.  This
proposal batch makes none.

## Tracking

`TRACKING.md` binds all 12 leads to this umbrella PR and to future focused
execution PRs.  Merging this proposal does not mark an experiment performed.
