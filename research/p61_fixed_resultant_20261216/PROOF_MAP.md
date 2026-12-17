# Proof map for the fixed-degree resultant

The construction follows the binary-form argument in [#8408](../p61_projective_degree_20261215/REPORT.md). The [pinned paper](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/v2/paper.pdf), section 5.2, gives the affine summation recurrence. The new files prove the determinant, degree and nonvanishing steps directly. No theorem identifying summation roots with points on a curve is imported. All new declarations are in the namespace FixedResultant. [pcc:unverified]

## What is unconditional under the stated field hypotheses?

For $A,B$ in a field $F$, assume the short Weierstrass curve is elliptic and $4\ne0$. Fix the first label and twelve further labels in $F$. [stablePrefix](StablePrefix.lean) constructs a bounded prefix whose translated polynomial is specified for **every** final label. Under every field map from $F[X]$ this translated polynomial is nonzero as a polynomial in the output. This permits roots and degree drops. It uses no root-free hypothesis on the cubic over the base field. The pre-translation bounds are $4,096$ on the output degree and $53,248$ on each coefficient's parameter degree. [pcc:unverified]

## Algebra and specialization

| Module | Key declarations | Reason for the step |
|---|---|---|
| [FixedProduct](FixedProduct.lean) | factor, value, fixedProduct | An infinite root has affine factor one. Each such factor contributes the coefficient of degree two of the other polynomial. Mathlib's degree increment and product identities retain all repetitions. |
| [ProjectiveRoots](ProjectiveRoots.lean) | allRoots | Over an algebraically closed field, enumerate actual roots with multiplicity and add a copy of infinity for every missing degree. |
| [Triangle](Triangle.lean) | tri, triDegree, triMap, triValue, triInfinity, triWidth | Evaluate the quadratic in the eliminated coordinate. Each finite root produces the same quadratic in the new output, with arguments permuted. Infinity produces a square. |
| [TriangleRegular](TriangleRegular.lean) | curveSimple, triNonzero | If the top two coefficients vanish, use nonsingularity to exclude a repeated cubic root. |
| [FormStep](FormStep.lean) | step, stepMap, stepDegree, triBox, stepBox | Form a determinant with the declared degree of the previous form. Its size does not depend on any specialized leading coefficient. |
| [ProductStep](ProductStep.lean) | stepFactor, stepProduct, stepNonzero | Multiply the contributions over the algebraic closure. Each is nonzero. Descend nonvanishing through the field embedding. |

In [Mathlib's Sylvester matrix](https://github.com/leanprover-community/mathlib4/blob/56a005855ea17e0b0958f73ec801ae140b0a1679/Mathlib/RingTheory/Polynomial/Resultant/Basic.lean#L39-L56), the first $m$ columns use the second polynomial and the remaining $n$ use the first polynomial. Increasing the declared first degree by one adds a signed leading coefficient of the second polynomial. With $n=2$ the sign is positive. This is where keeping the same declared degrees for all coefficient maps matters. [pcc:unverified]

## Two independent degree bounds

| Module | Key declarations | Argument |
|---|---|---|
| [ResultantWidth](ResultantWidth.lean) | resultantWidth | A determinant term takes one entry per column. With coefficient bounds $b,c$ and declared degrees $m,n$, this gives $mc+nb$. |
| [SwapWidth](SwapWidth.lean) | flipCoeff, flipWidth | Swapping the variables transposes the coefficient table. The bound on all coefficient degrees becomes an ordinary degree bound. |
| [Bidegree](Bidegree.lean) | Box, boxResultant, boxLift | Apply the determinant bound in both directions using the swap homomorphism. |
| [ChainDegree](ChainDegree.lean) | chainMap, chainDegree, labelBox | Start with one linear term, then adjoin the remaining labels from right to left. Track the declared degree by the list length. |
| [PrefixList](PrefixList.lean) | shiftEntries, asForm | Pad to the required length and prove that the Horner shift agrees with polynomial composition. |
| [StablePrefix](StablePrefix.lean) | chainNonzero, labelNonzero, translateNonzero, stablePrefix | Apply nonvanishing after mapping to the target field, then use inverse translation. |

## The conditional endpoint

[MatchRoots](MatchRoots.lean) erases the final position and one starting position **before** mapping the remaining positions to their labels. Exactly twelve positions remain, including any repeated values. The list order is the one selected by Lean for that finite set. [pcc:unverified]

The predicate **Matches** specifies the translated polynomial, maps its coefficients to the field, and asks for the product indexed by relative sign classes with prescribed factors for each representative. It permits a scalar and does not ask the user to provide a degree bound, nonvanishing proof or candidate polynomial. To discharge it, one would have to identify each quadratic with the two signed extensions under the group law and prove that the final enumeration counts each prefix index with the correct multiplicity. A set equality of roots alone would be insufficient. [pcc:unverified]

The theorem **intervalBound** supplies [the required nonvanishing field by field](../p61_split_order_20261216/FieldCounts.lean) and invokes [the order comparison](../p61_split_order_20261216/IntervalOrder.lean). Its interval assumptions are those of [Inputs](../p61_interval_targets_20261215/TargetFamily.lean) with primality and ellipticity. The only additional hypothesis is Matches. The result concerns distinct projected residual events for one ordered tuple. [pcc:unverified]

## Controls and trust

The [control](controls.rs) constructs the Sylvester matrix directly, using descending coefficients, and computes its determinant by row elimination. The second calculation multiplies independent finite and infinite evaluations. The [CSV](controls.csv) includes zero polynomials on the quadratic side. There are $\binom{q+d}{d}$ projective multisets and $(q-1)q^3$ scalar and coefficient choices per multiset. Mismatches in the last columns are for the deliberate change to the first degree only. The counts cover split multisets in the base field. They do not test the group interpretation. [pcc:unverified]

The [replay](replay.sh) checks [source hashes](sources.sha256), verifies pinned tool and source versions, rebuilds the Rust controls, then runs Lean and compares the [audit](audit.log) and [kernel replay](kernel.log) with the committed logs. The [earlier diagnostic](../p61_interval_rate_20261215/dependencies.log) identifies an admission in an upstream challenge statement. The local transitive audit excludes it from the proofs here. See the [report](REPORT.md) for commands. [pcc:unverified]
