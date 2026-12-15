# Proof map for the limit of the interval estimates

[PR #8404](https://github.com/isogeny-labs/crypto/pull/8404) · [Plan](PLAN.md) · [pcc:unverified]

## Instance review before construction

Use the existing [finite theorem](../p61_interval_expectation_20261215/Interval.lean) at c0e14ba24 and Lean 4.35.0, commit eb6cafb7290e8bd5f2937522d8d804f58f02bafc. The [previous review](../p61_interval_expectation_20261215/PROOF_MAP.md) identifies the CryptoLean comparison at 74f8e91395ec7dddc457f858b7aca9b34fe1a7a4. This study imports neither CryptoLean nor Mathlib. It uses rational order tests for countably many bounds. Interpretations using real suprema are separate. [pcc:unverified]

| Review field | Instance |
|---|---|
| Structure above | A Cold.Book with Cold.Inputs, finite lists of nonnegative rational masses and natural time. |
| Theorem used as stated | Cold.fromInputs, Cold.phases and IntervalGrowth.growth from #8397 give the same explicit integer bound at every horizon. Cold.uniform checks the existing quantifier order. |
| Object | A single rational execution law. One finite book pays for all ticks up to each requested horizon. Its complete progress masses can extend beyond that horizon. |
| Assembly probe | First apply the existing growth estimate, price implication and P-61 arithmetic with arbitrary books. Then compose the account bound with the mass identity and the horizon independent price bound. |
| Missing components | Account indexing, finite charge coverage, conservation through a time cutoff, unfinished mass estimate, passage to all horizons and controls. A local program simulation is outside this implication. |
| Inheritance | Reuse the operations below. The new objects adapt the probability argument to the particular bill structure of #8397. |

| Operation | Existing implementation or law | Consumer |
|---|---|---|
| Price a complete trial | Cold.Trial, Cold.Valid, Cold.spent | Trial accounts |
| Index model costs | Cold.Model, Cold.cost, Cold.total, Cold.work | List of accounts |
| Split work by owner | List.filter, List.sum_cons, List.sum_append, IntervalEnergy.addBounds | Account check |
| Add mass and compare | Rat.add_le_add_left, Rat.mul_nonneg, Rat.natCast_add, Rat.mul_le_mul_of_nonneg_right | Stopping and tails |
| Uniformize an integer bound | Cold.fromInputs, Cold.phases, IntervalGrowth.growth | Unbounded theorem |
| Specialize field size | IntervalLength.p61 | P-61 corollary |

## Composition and fidelity

The proof first adds the costs of accounts that already exist in the old book. It then relates a list of elapsed steps to those accounts. The clock conserves mass before applying any price. The proof of convergence uses rational inequalities at arbitrary horizons, so the interface needs no irrational cost fields. One-step balances give a second way to discharge the finite tests. Neither branch assumes independence of successive costs. [pcc:unverified]

| Claim and declarations in [Tails.lean](Tails.lean) | Hypotheses and conclusion |
|---|---|
| [Account totals](Tails.lean#L18) · join, trialsMass, modelsMass, ledger | Arbitrary finite lists. The sum of capacities is Cold.work including failed and successful contributions. |
| [Ownership](Tails.lean#L67) · split, covered | Filtering by owner partitions mass. If every bill passes its test and no state remains, the total fits. Nothing proves that a program recorded the right owners. |
| [Cutoff](Tails.lean#L112) · Law.liveNN, paidNN, conserve, truncated | Given a Law, nonnegative masses, initial normalization and conservation imply the cutoff identity for all natural times including zero. |
| [Termination](Tails.lean#L148) · Law.bounds, tail, exceed, terminates | A common rational bound implies convergence at every positive rational tolerance. An integer bound also gives an explicit tail inequality. Exceed uses Rat.lt_floor_add_one. |
| [Agreement](Tails.lean#L199) · Law.later, sameBounds | Under a finite tail bound, partial tails and completed costs have identical rational upper bounds. The equality of real suprema is an interpretation. |
| [One-step payments](Tails.lean#L237) · prepend, reserves | Given an Advance for each step and nonnegative closing balances, earlier balances pay later ticks by induction on the cutoff. |
| [Uniform bound](Tails.lean#L270) · charge, mean, limit, uniform, evidence, localUniform, p61 | For every fixed k, c, j, one K works at all sizes satisfying the inequalities in #8397. Either Evidence or Local suffices. The finite inputs and assignments remain hypotheses, including on P-61. |
| [Positive control](Tails.lean#L414) · Control.one, coinTicks, coinStep, coinFinal, coinLocal, coinCover, coinMean, coinLive | One is the single-account adapter also used in the negative control. The geometric law has nonempty support at every depth. The price instance is synthetic. The local proof of its mean avoids coinTicks. |
| [Failure controls](Tails.lean#L520) · Control.missed, unbounded, movingPrices, noUniformPrice, wrongAccount, orphan | Explicit conserved law with incomplete eventual mass, time-dependent prices and no fixed price for the tested constants. Two independent tests reject an overdrawn account and an unassigned state. |

The module contains 39 named theorem checks in [axioms.log](axioms.log). The [audit](audit.log) covers 86 declarations including generated equations. The [replay](replay.sh) builds the imported file, checks its previous axiom output, runs the assembly probe, compiles the study and checks the result against the recorded audit. The two local proof interfaces are candidates for reuse in other cost studies. No change to an upstream library is needed for this instance. [pcc:unverified]
