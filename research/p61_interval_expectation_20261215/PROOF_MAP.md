# Proof map for the fixed-arity interval cost

[PR #8397](https://github.com/isogeny-labs/crypto/pull/8397) · [Source](Interval.lean) · [Compiler output](axioms.log) · [Transitive audit](audit.log) · [pcc:unverified]

## Library and assembly review

The first draft preceded the repository's instance review. This table records the review before consolidation. Lean 4.35.0, commit `eb6cafb7290e8bd5f2937522d8d804f58f02bafc`, supplies all imported code. No Mathlib or CryptoLean dependency. For comparison the cited upstream proof uses Mathlib v4.35.0. The [CryptoLean revision reviewed](https://github.com/aburan28/crypto-lean/tree/74f8e91395ec7dddc457f858b7aca9b34fe1a7a4) includes an [arity threshold](https://github.com/aburan28/crypto-lean/blob/74f8e91395ec7dddc457f858b7aca9b34fe1a7a4/CryptoLean/OpenProblems/PrimeFieldICThreshold.lean) about binary entropy and solving degree. It supplies no implication about the fixed counting theorem's input length or the conditional trial costs here. [pcc:unverified]

| Review field | Application here |
|---|---|
| Structure above | Lean natural number widths and exponentiation, ordered rational arithmetic, finite lists with additive totals. No curve type or group law is defined here. |
| Existing results | Use the core order, power and list laws below as stated. No theorem found directly composing these trial costs, weights and encoding. |
| Instance | A book is nonnegative rational event mass with constraints for setup, draws, matrix attempts and blocks. The lists record finite sums and carry no transition semantics. |
| Assembly probe | Apply `Cold.uniform` with arbitrary contracts, then specialize the natural inequalities to 420 and the 61-bit modulus. Check the nonempty example book separately. This supplies no book for a curve. |
| Missing components | Clipped weight comparison, summation across models, event accounting, length conversion and the final natural exponent inequality. Generic retry accounting and the explicit polynomial majorant are candidates for library reuse. |
| Inheritance | The next table identifies the components, with the proof chain below. |

| Operation | Existing law or instance | First consumer |
|---|---|---|
| Binary integer widths | `Nat.log2_lt`, `Nat.log2_self_le` | `width_le_iff`, `width_top` |
| Compare powers | `Nat.pow_le_pow_left`, `Nat.pow_le_pow_right`, `Nat.pow_le_pow_iff_left` | `time_bound`, `growth` |
| Absorb polynomial | `Nat.lt_mul_div_succ`, `Nat.mul_div_le`, `Nat.lt_two_pow_self` | `polynomial_bound` |
| Rational order | `Rat.mul_le_mul_of_nonneg_left`, `Rat.mul_le_mul_of_nonneg_right`, `Rat.add_le_add_left` and `Rat.add_le_add_right` | `product`, shared `addBounds`, `totals` |
| Cancel positive denominators | `Rat.le_of_mul_le_mul_right`, `Rat.div_mul_cancel` | `compareWeights`, `divide`, `fromInputs` |
| Sum over models | `List.map_cons`, `List.sum_cons`, additive rational instances | `sumBound`, `aggregate`, `weighted` |
| Join a count to its price | `Rat.natCast_mul`, `Rat.natCast_add`, `Rat.natCast_pow` | `coldGrowth`, `uniform` |

### Proof chain and fidelity

The three independent inputs are the rate at encoded length, the geometric estimates, and local price and progress certificates. The length and clipping lemmas discharge separate arithmetic obligations. The energy estimate bounds the weighted draw total. For each list add trial inequalities, bound total completions by their parent entries, then sum across models. Substitute the weighted draw estimate, apply the six price bounds and take the uniform integer cube majorant. The quantified constant precedes every input and horizon. [pcc:unverified]

| Claim and owner | Kind and hypotheses | Exact scope of the checked statement |
|---|---|---|
| `IntervalLength.width_le_iff`, `width_top`, `prefix_bound`, `length_bound`, `time_bound`, `reduced_bound` | Arithmetic obligations for the five widths, seven letters, five separators, reduced inputs and fixed rate | Natural number sizes and an assumed time bound. No equality between an imported Turing machine and this arithmetic is proved. |
| `IntervalLength.p61` | Size instance | The seventh-root floor, 70 prefix bits, 380 total symbols, 376 internal units and the factor 512 at the full envelope. No run of the program. |
| `IntervalGrowth.polynomial_bound`, `growth` | Laws over naturals with $h^7\le p$, $h\ge1$, $2^L\le2p$ | Explicit uniform cube inequality. The cost of a phase is a separate input. |
| `IntervalClip.words`, `clipping` | Weight comparison for rational $9\le x\le y$ and $z\ge0$ | Both clipping inequalities above the threshold. Inactive branches are explained in the report. |
| `IntervalEnergy.addBounds`, `hitsPositive`, `pointwise`, `sumBound`, `acceptedMean` | Rational inequalities with a list of models satisfying the energy and clipping hypotheses, mean weight and residual sum bounds | Ratio of sums, including zero-weight cases. No point-count or geometric theorem is formalized here. |
| `Cold.totals`, `single`, `aggregate`, `coldCost` | Finite accounting over `Trial`, `ValidModel` and `Book` | Charges on all outcomes, bounded by the local prices. The model does not produce event masses from code. |
| `Cold.weighted`, `useEnergy`, `energyScale` | Alignment, average bounds and a separate sufficient scale inequality | Entries must refer to the same models and accepted weights. The scale lemma uses only the three displayed scalar estimates in the report. |
| `Cold.fromInputs`, `phases`, `coldGrowth`, `uniform` | Endpoints given the specified price, weight and local trial assumptions | For all finite books, a natural upper bound whose cube is at most a common constant times $p$. The passage to infinite expected work uses monotone convergence outside Lean. |
| `Cold.failureCost`, `sampleTrial`, `sampleModel`, `sampleWork` | Abstract controls | The failure example has no hypothesized total charge bound. The positive example satisfies the bookkeeping contracts, with no claim of a curve realization. |

All rows use the same [printed axioms](axioms.log), [transitive receipt](audit.log) and [replay](replay.sh). The definitions of the clipped polynomial, width, projected energy sum and event lists are opened to expose the exact products or sums specified in #8357. Their case-specific equalities do not follow from library order laws alone. The private lemmas isolate denominator positivity, swaps and the seven-factor comparison. The list alignment is a proposition on existing lists. Its only role is to preserve which mass belongs to each row count and hit rate. No resource limits are raised in Lean. [pcc:unverified]

The assembly probe in the replay uses the theorem as stated and substitutes the P-61 size, with `Cold.Inputs` still required. Further upstream candidates are the generic sum and weight transport lemmas. The proof remains one module to permit the repository's standalone import audit without Mathlib downloads. No changes to the external shared library were made. [pcc:unverified]
