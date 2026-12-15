# Proof map for population costs

[PR #8407](https://github.com/isogeny-labs/crypto/pull/8407) · [pcc:unverified]

## Instance review

| Review | Application |
|---|---|
| Structure above | Lean 4.35.0 lists, natural widths and rational order. The [cost book](../p61_interval_expectation_20261215/Interval.lean) in #8397, [moment theorem](../p61_interval_moments_20261215/Moments.lean) in #8400, and [event law](../p61_interval_flow_20261215/Flow.lean) in #8405. |
| Theorems used as stated | FirstMoment.uniform controls a book. Flow.priced and Flow.exactMean control an event process. The [library review](../p61_interval_expectation_20261215/PROOF_MAP.md) pins CryptoLean at 74f8e91395ec7dddc457f858b7aca9b34fe1a7a4. The current application uses the three study interfaces directly. |
| Instance | Build one Cold.Book from a finite population and a distribution over its retained entries. Use an empty trial list at rejected entries. Only the clock of paid events is modeled. |
| Assembly probe | [Probe.lean](Probe.lean) first applies FirstMoment.p61 and Flow.priced assuming the book equality, with the stated order and field size. The construction must discharge the equality and produce the book. |
| Missing components | First build the trial records, then active and omitted model records. Induct over the population correspondence and construct setup. Finish with the instance of FirstMoment.uniform. Test a two-entry population and an incorrect setup denominator. |
| Scope | No novel general-purpose group or probability library. This construction depends on the prices and exact record fields of the interval studies. An implementation, its timing, the external counting machine, the geometry and the correctness of returned values remain separate. |

## Inheritance before construction

| Operation | Reused law | Consumer |
|---|---|---|
| Positive rates and inverse | Flow.Chance.nn, Flow.Price.per, Flow.Price.cancel | Expected starts, exits and waiting time |
| Nonnegative products and rational order | Rat.mul_nonneg, Rat.mul_le_mul_of_nonneg_left, Rat.le_of_mul_le_mul_right | Local trial validity and success floors |
| List sums and matching | Cold.total, Cold.Match.cons, IntervalEnergy.addBounds | Identity of total mass and price, including discarded entries |
| Coverage and acceptance | IntervalEnergy.hitsPositive, FirstMoment.Fits and FirstMoment.assemble | Nonzero support and first-moment conditions |
| Event estimates | Flow.exactMean, Flow.priced, Flow.adaptive | Fixed price, changing matrix rates and observables with zero matrix charge |
| Input widths and growth | IntervalLength.reduced_bound, FirstMoment.uniform | Charge envelope and single constant independent of sizes and horizons |

For an expected exit mass x and a rate s, expected starts equal x/s. The charges on failures and exits add to base times starts plus extra times exits. Use the resulting equality at verification, at matrix trials and at draws. Add entries in the order of the full population. The rejected entries contribute zero to this sum. Retain them in the acceptance denominator. Apply the fixed-law and variable-rate inequalities before eliminating the cost book with the first-moment theorem. [pcc:unverified]
