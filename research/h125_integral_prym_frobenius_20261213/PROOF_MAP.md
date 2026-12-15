# H125 proof map

Verification state: direct Lean 4.34.1 compilation passed against pinned
mathlib `d13f23b723b8a846827a245b89c10fc7d3f11612`; the statements below remain
`[pcc:unverified]` because no independent PCC verdict was minted.

| Report statement | Lean declaration | Exact formal hypotheses | Status and boundary |
| --- | --- | --- | --- |
| For a zero-sum integer trace triple, `-2 e2` is the sum of its three squares. | `H125IntegralPrymFrobenius.neg_two_e2_eq_sum_squares` | `t0 t1 t2 : Int`; `t0+t1+t2=0` | Checked. Pure integer identity; does not construct traces. |
| A common residue modulo three forces `3 | e2`. | `H125IntegralPrymFrobenius.three_dvd_e2_of_common_residue` | `3 | t0-t1`; `3 | t0-t2` | Checked. Pure divisibility; does not prove the cover counts supply the premises. |
| The exact `(e2,e3)` pair is invariant under cyclic twist relabeling. | `H125IntegralPrymFrobenius.integral_pair_rotate` | `t0 t1 t2 : Int` | Checked. Cyclic permutation only; no cover isomorphism is formalized. |
| A deterministic decoder gives equal outputs on a feature supplied equal at `x` and `neg x`. | `H125IntegralPrymFrobenius.decoder_equal_of_even_feature` | Arbitrary types `X,F`; functions `feature`, `neg`, `decode`; premise `feature x = feature (neg x)` | Checked. The measured H125 feature equality is an input premise, not a theorem about Miller covers. |
| No deterministic decoder can return two supplied unequal labels from such an even feature. | `H125IntegralPrymFrobenius.no_decoder_of_even_feature_and_unequal_labels` | Same arbitrary feature/negation setting; feature equality and label inequality premises | Checked. Conditional obstruction only; no scalar-label stream was created by H125. |
| Base-five quotient and remainder reconstruct the natural number. | `H125IntegralPrymFrobenius.radixFive_reconstruct` | `k : Nat` | Checked arithmetic. |
| The base-five digit is below five. | `H125IntegralPrymFrobenius.radixFive_digit_lt` | `k : Nat` | Checked arithmetic. |
| Division by five strictly descends for a positive natural number. | `H125IntegralPrymFrobenius.radixFive_strict_descent` | `k : Nat`; `0 < k` | Checked arithmetic. |
| Correct quotient and digit recover the natural number. | `H125IntegralPrymFrobenius.recover_of_correct_radixFive_digit` | `k q d : Nat`; `q=k/5`; `d=k%5` | Checked arithmetic; no elliptic-curve recovery theorem. |

## Open geometric theorem

The report's candidate explanation that elliptic negation pulls the normalized
`Q` cover family to the `-Q` family up to a constant and cubic-twist
permutation has no corresponding Lean declaration. Neither the Miller divisor,
normalization, Kummer cover, Prym, point counts, subgroup map, scalar identity,
nor complexity statement is formalized here.
