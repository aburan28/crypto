# Post-pencil prime-field ECDLP leads

**Date**: 2026-12-10

**Proposal PR**: https://github.com/isogeny-labs/crypto/pull/7616

**Status**: five proposals, all `designed, not run` and `[pcc:unverified]`.

## Objective and origin

The local pencil-discriminant diagnostic in execution PR #7611 found four
candidate relations but zero exact curve relations at p=127, and no shared
factor at p=8191.  This batch therefore changes the question from "can two
spectra share a factor?" to "which algebraic object returns an exact point,
multiplicity and curve relation?"

The common obstruction remains the section criterion: a selector or point label
is useful only with a cheap inverse into a relation module.  Every lead below
has an explicit inverse and a direct enumeration, Semaev or group-sum reference.
Novelty is unverified; `SOURCES.md` records the KB and repository review.

## Inventory

| ID | Mechanism | Exact inverse | Matched reference |
|---|---|---|---|
| `LEAD-POST-contact-restriction-gcd` | Discriminant of a target-selected pencil **restricted to E** | Repeated residual root gives a contact point and multiplicity | Ambient-pencil diagnostic and Semaev solve on the same relation space |
| `LEAD-POST-semaev-repeated-root-inverse` | Discriminant of a Semaev branch in a summand variable | `gcd(S_3, partial_t S_3)` recovers the repeated coordinate | Full Semaev root solve and sign enumeration |
| `LEAD-POST-dual-tangent-incidence` | Exact incidence query against the dual tangent set | A hit returns `P` with `2P+Q=O` | Tangent scan and repeated-root Semaev solve |
| `LEAD-POST-osculating-conic-residual` | Target-conditioned conic with second-order contact | Residual intersection returns the missing point | Direct residual group sum and the corresponding Semaev system |
| `LEAD-POST-third-order-contact-cubic` | Target-conditioned cubic with third-order contact | Residual intersection returns the missing point | Direct residual group sum and the corresponding Semaev system |

## Common experimental contract

1. **Public synthetic inputs only.**  Use nonsingular short-Weierstrass curves
   over the frozen primes in `seed-manifest.json`.  Record curve coefficients,
   group order, selected prime-order subgroup, generator, factor base and every
   exceptional-point convention.  Smoke fixtures never support a scaling claim.
2. **Frozen randomness.**  All curve, base, target, pencil, contact and holdout
   streams are fixed before outcomes.  Tune only on development cases and use
   the fresh holdout unchanged.
3. **Coordinate-only targets.**  A target enters through `(x(Q),y(Q))`.
   Known-scalar fixture generation is excluded from the online interval.  Every
   relation is replayed by exact curve arithmetic; every completed recovery
   checks `[k]G=Q`.
4. **Nontrivial relations.**  Record identity, negation, repeated-point and
   trivial-relation exclusions.  A contact root at a base point or a degenerate
   chart is not counted as a new relation.  Measure independent relation rank,
   not only candidate count.
5. **Matched costs.**  Charge curve/base setup, linear-system construction,
   resultants/discriminants, gcd/root recovery, misses, exceptional charts,
   relation verification, linear algebra, descent and final verification as
   applicable.  Cold one-target cost is primary.  Report native counters in
   separate units and apply the `w=0,0.1,1` GAE band to unpriced native work.
6. **Controls.**  Each lead has a planted exact relation, a matched random null,
   an off-curve or malformed-input rejection, and an A/A reference copy.  A
   failed control makes the affected result inconclusive.
7. **Native execution.**  Use Rust or an existing native backend.  Reuse the
   pencil crate where applicable.  No Python research or benchmark path is
   introduced.
8. **No silent strengthening.**  A component result stays at component scope.
   A complete ECDLP or matched-rho statement requires a fresh full-pipeline
   protocol, independent replay and the repository validation/dashboard gates.

## Uniform closure vocabulary

Let `C` be fully charged candidate cost and `R` the matched reference cost in
the same unit and interval.

- **Positive**: the lead-specific structural gate passes, every accepted answer
  is an exact nontrivial relation, sufficient rank is measured, and `C/R <=
  0.90` on all three development sizes and the fresh holdout.
- **Negative for this protocol**: the proposed inverse fails on valid planted
  inputs, all outputs are trivial/artifacts, or no cost gain exceeds A/A across
  the frozen panel.  This is not universal nonexistence.
- **Obstructed**: exact relations exist but construction, memory, recovery or
  verification exceeds the named reference budget.
- **Inconclusive**: controls fail, the encoding is inequivalent, coverage is
  insufficient, or resource limits prevent the frozen comparison.

`CLOSURE_EXPERIMENTS.md` gives a separate discriminating experiment and all four
decision conditions for every lead.  `TRACKING.md` leaves execution PRs pending.
Merging this proposal does not mark any experiment performed.
