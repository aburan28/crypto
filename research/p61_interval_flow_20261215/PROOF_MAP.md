# Proof map for interval event costs

[PR #8405](https://github.com/isogeny-labs/crypto/pull/8405) · [pcc:unverified]

## Instance review before writing Lean

| Field | Choice |
|---|---|
| Structure above | Ordered rationals and finite lists in Lean 4.35.0. Cold.total in [#8397](../p61_interval_expectation_20261215/Interval.lean) and the rational cutoff argument of [#8404](../p61_interval_tails_20261215/Tails.lean). |
| Existing result as stated | Retry.Law.exceed chooses a horizon at any positive tolerance. IntervalGrowth.growth converts a uniform cost scale to a cube bound. Use these results unchanged. The prior [library review](../p61_interval_expectation_20261215/PROOF_MAP.md) pins CryptoLean at 74f8e91395ec7dddc457f858b7aca9b34fe1a7a4. The entropy threshold there does not give the event balance below. |
| Instance | The [interval study](../p61_interval_m7_20261215/REPORT.md) viewed at attempt boundaries. One setup, a fixed finite mixture, a counter of missing rows, a matrix trial phase and a verification phase. Entries carry rational expected prices conditional on the phase. |
| Probe | Apply the earlier growth and horizon lemmas with variables, then at the published P-61 sizes. Test positivity, rational cancellation and list arithmetic. |
| Missing pieces and order | Build the one-step expectation on these states, check the candidate prices locally, bound the unfinished amount with the unit event clock, then specialize to charges and two-model controls. A general finite-state reward library could own the residual estimate. Here the domain and proof remain specific to these phases. |
| Scope | Standard Lean only. No group instance, no equality of event counts with machine time, no assumed Cold.Book. The identity of transition probabilities for an actual implementation remains an external obligation. |

## Inheritance and proof plan

| Operation | Existing law or object | First use |
|---|---|---|
| Mixture | Cold.total, List.map_cons, List.sum_cons | Sum over models conditional on acceptance |
| Nonnegative weighted comparison | IntervalEnergy.addBounds, Rat.mul_le_mul_of_nonneg_left | Order on continuation charges |
| Event balance | Rat.div_mul_cancel, Rat.natCast_add, rational ring operations | One equation for each phase |
| Finite horizons | Natural induction, Rat.mul_add, Rat.mul_assoc | Truncated expected cost and survival probability |
| Tolerance | Retry.Law.exceed | Pass to the exact rational mean |
| Growth | IntervalGrowth.growth, IntervalLength.p61 | Apply an explicit phase bound at every admissible size |

Write the nonterminal continuation operator as Q. Substitute the closed price V into V = c + QV by phase. At horizon j iterate from zero to obtain the truncated charge C and from one with zero prices to obtain survival S. By positivity and linearity, the residual V minus C lies between zero and B times S when B bounds the finitely many reachable values of V. For unit prices, j times S is at most C, which is at most the unit potential. Apply the rational horizon lemma. The initial charge for one-time work is paid outside setup. [pcc:unverified]

## Comparison extension

For the adaptive matrix variant, keep the existing adjust, comparison, clock, reserve and finiteCap. The general Prefix relation permits undercharging, so equality needs a second relation with exact immediate prices. At zero matrix charge, the reserves just before and after a matrix trial are equal. Consequently the same one-event identity holds at every admissible matrix rate. Use linearity and positivity of the adjusted operator to propagate the bound on the horizon times the residual. The clock comparison absorbs the constant term. Apply Retry.Law.exceed at setup. This is specific to charges that vanish at a matrix event. [pcc:unverified]
