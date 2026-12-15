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
