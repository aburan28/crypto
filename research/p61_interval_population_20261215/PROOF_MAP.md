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
| Event estimates | Flow.exactMean, Flow.priced | Fixed price and upper bounds for changing matrix rates |
| Input widths and growth | IntervalLength.reduced_bound, FirstMoment.uniform | Charge envelope and single constant independent of sizes and horizons |

For an expected exit mass x and a rate s, expected starts equal x/s. The charges on failures and exits add to base times starts plus extra times exits. Use the resulting equality at verification, at matrix trials and at draws. Add entries in the order of the full population. The rejected entries contribute zero to this sum. Retain them in the acceptance denominator. Apply the fixed-law and variable-rate inequalities before eliminating the cost book with the first-moment theorem. [pcc:unverified]

## Results of the assembly

All theorem links below point to the actual declarations. The [axiom output](axioms.log) and [audit](audit.log) distinguish named results from generated equations. [pcc:unverified]

| Result | Hypotheses and conclusion |
|---|---|
| [Trial split](Population.lean#L9) through exits | A positive exit probability at most one, nonnegative exit mass and two nonnegative prices. Expected starts equal mass divided by probability. The base is charged on every start. |
| [Retained record](Population.lean#L54) through activeCost | Nonnegative prices, normalized nonnegative mass and Flow.Model rates. Matrix and exit rates at least one half imply Cold.ValidModel. The three list charges sum to the conditional block value including repeated blocks, multiplied by the mass. |
| [Rejected record](Population.lean#L111) through omittedCost | Nonnegative order and support. An empty list for each trial phase gives zero work, even at zero support. The formal quotient in the wait field is never used as a probability. |
| [Correspondence](Population.lean#L135) through align | One permitted action per raw list occurrence. Only zero weights can be omitted. Accepted rates and masses agree with the raw occurrence. Positive hit counts, supplied by IntervalEnergy.hitsPositive, justify cancellation. The resulting Cold.Match covers the entire raw list. |
| [Setup](Population.lean#L191) through book | Population includes the lift mean, average residual, model bounds, the sampling law and alignment. Local supplies only prices per entry. The constructed book meets FirstMoment.Conditions and has the stated total charge. |
| [Proposal](Population.lean#L279) | Each individual coin is in the unit interval. The occurrence probability times the aggregate acceptance equals the raw coin divided by population size. The upper half of the interval needs the pointwise cap. |
| [Common bound](Population.lean#L310) | FirstMoment.uniform and the book equality bound the fixed-rate mean plus startup and all permitted finite expected charges plus startup. The constant depends on the fixed price and degree parameters. |
| [Frame bounds](Charges.lean#L25) through prices | The exponent-42 rate applied at reduced lengths bounds their sum without assuming monotonicity. The two separate price envelopes may each use a full list, so their existence is a local cost assumption and cannot certify a trace. |
| [Family](Charges.lean#L103) and p61Costs | For fixed A, k and time, one rate constant supplies one K for every admissible size, population, price schedule and horizon. The P-61 corollary has the same population and price assumptions. The proof uses integer size conditions only. |
| [Controls](Controls.lean#L31) | Two full toy populations, including repeated entries, satisfy the family implication for unit timing. The checks cover the wrong setup, two aggregate prices, an oversized coin and a sharp boundary on frame count. The oversized row passes Fits and its population has aggregate acceptance one. It fails the cap. No claim that this row was made by the prescribed clipping formula. |

Both the [input audit](../p61_interval_expectation_20261215/PROOF_MAP.md) and the [event proof](../p61_interval_flow_20261215/PROOF_MAP.md) carry separate assumptions. No import of the external counting theorem, no implementation-to-event correspondence, and no geometric proof are introduced here. [pcc:unverified]
