# Proof map for the invariant differential

The main results are [classify](ClassifySigns.lean) and [fresh](Fresh.lean). All modules use `InvariantForm`. Start from the [interval inputs](../p61_interval_targets_20261215/TargetFamily.lean), including an elliptic curve over a prime field, a root-free cubic, $h\ge32$ and $h^7\le p-1$ with $p<(h+1)^7$. Labels may repeat. The classification works for each fixed list of labels and each choice of reference signs. The exclusion of observed tags uses a reference event in the same sample. [pcc:unverified]

## Differentiating the generic sum

| Module | Declarations | Argument |
|---|---|---|
| [ExtendDX](ExtendDX.lean) | parameter | Transport the polynomial derivation through base change of Kähler differentials for a formally étale algebra. |
| [ParameterField](ParameterField.lean) | parameterTower, localY, localSq, baseInj, derivativeExists | The fraction field is a localization. The [generated extension](../p61_label_radicals_20261216/SeparableRoots.lean) is separable. Compose the two maps and apply the parameter theorem. |
| [Speed](Speed.lean) | speed, velocity | Differentiate the curve equation, using nonsingularity at zero ordinates. |
| [SlopeRate](SlopeRate.lean) | slopeRate | Differentiate the slope by separate secant and tangent calculations. |
| [SumRate](SumRate.lean) | chordRate, recover | Differentiate the third abscissa. Recover the zero-output case using negation and a rearranged group relation. |
| [CurveForm](CurveForm.lean) | valueNeg, invariant | The resulting scalar defines an additive homomorphism on points including infinity. |
| [SignedLift](SignedLift.lean) | baseElliptic, lift, speedLift | Signed lifts are affine points after base change. Their values are the label divided by the chosen signed root. |
| [Obstruction](Obstruction.lean) | balanceOfZero, genericBalance, noIdentity | Apply the homomorphism to a zero sum and group the terms. The [independence lemma](../p61_label_radicals_20261216/GenericSum.lean) applies because all net counts have absolute value at most fourteen. |

The scalar is evaluated using one derivation on a field of functions. The proof uses the concrete formula on affine points, then checks additivity. There is no derivation sending the variable to one on the [full algebraic closure](../p61_label_radicals_20261216/PerfectField.lean). The extra scalar tower in ParameterField only concerns the generated subfield. [pcc:unverified]

## From thirteen signs to a permanent index

| Module | Declarations | Argument |
|---|---|---|
| [Abscissa](Abscissa.lean) | sameAbscissa | For a finite prefix sum with the last abscissa, a choice of the last sign cancels the prefix. |
| [LastSign](LastSign.lean) | prefixUnbalanced | If a different completion balanced, pair it on the actual curve. The [actual sum](../p61_scaled_group_20261215/Transfer.lean) is also zero, so cancellation forces the actual final letter. A complete pairing is excluded. |
| [RelativeSigns](RelativeSigns.lean) | compareBits, align | The [twelve-bit index](../p61_last_coordinate_20261215/Signs.lean) fixes the thirteen comparisons up to global reversal. The comparison at the final position is unrestricted. |
| [Fresh](Fresh.lean) | permanent, extendBalance, fresh | Define persistence by the generic finite abscissa identity. A permanent observed index would yield a balanced completion, which the previous two lemmas exclude. |
| [Reversal](Reversal.lean) | balancedZero, cancelsAbove | Pairing balanced signs gives a zero sum, and a point canceling an affine lift is finite with its abscissa. |
| [ClassifySigns](ClassifySigns.lean) | balancedClasses, classify, avoidsBalanced | Identify the set of persistent indices with a set computed from the signed multiplicities. The equality is independent of the chosen generic radicals. |
| [LocalFactors](LocalFactors.lean) | toFactors, factors, bound | Build the [previous local record](../p61_scaled_group_20261215/LocalInput.lean) with the prescribed set and the proved exclusion of observed indices. |

## Remaining assumptions

[The orientation lemma](../p61_label_radicals_20261216/EventCharge.lean) supplies signs and a reference ordinate for any chosen event. The polynomial argument still needs compatible data for the same orientation. In particular [LocalFactors](LocalFactors.lean) takes a prefix form per tuple, a reference per occupied parameter and four polynomial conditions. The shifted form agrees with the product modulo the required power. The number of balanced indices equals its trailing degree. Constant terms for those indices vanish identically. Each observed event selects a constant term that vanishes at its parameter. The count across parameters still depends on these hypotheses. [pcc:unverified]

## Replay and trust

The [report](REPORT.md) gives replay commands. Keep the relative paths from [the source manifest](sources.sha256). The [Mathlib inventory](../p61_interval_expectation_20261215/PROOF_MAP.md) was extended with the formally étale base change formula, the finite separable field instance, the affine Weierstrass group formulas and the derivation power rule. The [upstream diagnostic](../p61_interval_rate_20261215/dependencies.log) identifies an admission in a challenge declaration. The [audit](audit.log) checks transitive axiom use in the local theorems. The [kernel log](kernel.log) lists the modules replayed. [pcc:unverified]

The [line controls](controls.rs) enumerate nonvertical split lines with root multiplicity and check both differentiated coordinate identities. The [sign controls](signs.rs) use a concrete binary ordering of the twelve comparison bits. Lean permits an arbitrary bijection to the 4,096 indices. Only cardinalities are compared. Neither control samples large interval tables or measures a computation on P-61. [pcc:unverified]

[The replay script](replay.sh) with `--build` checks hashes, pinned revisions, both CSVs and the Lean build. Its default mode also checks the axiom and kernel transcripts. [The renderer](render.sh) uses Inkscape, ImageMagick, Pandoc and pdfLaTeX with txfonts. [pcc:unverified]
