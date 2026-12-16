# Proof map for separation of label radicals

All nine modules use the namespace `LabelRadicals`. The main theorem is [positions](Positions.lean). It starts with membership in an actual [sample](../p61_last_coordinate_20261215/Compare.lean) of the [interval family](../p61_interval_targets_20261215/TargetFamily.lean). It rules out an identically vanishing reciprocal sum for any valid orientation and any system of generic radicals in a field into which the base polynomial ring embeds. [pcc:unverified]

## Proof dependencies

| Module | Main declarations | Role |
|---|---|---|
| [CubicLabels](CubicLabels.lean) | radIrreducible, radNonunit, radCoprime | The root-free cubic and the interval inequalities give distinct irreducible cubics, even when the linear coefficient vanishes. |
| [RadicalLaw](RadicalLaw.lean) | ownTerm, unitImage, separate | Descent of units along an injective integral extension replaces the specialization maps required by the earlier [separation lemma](../p61_last_coordinate_20261215/Separation.lean). |
| [GenericSum](GenericSum.lean) | rootNe, independent, smallCounts | Clearing denominators gives independence over the constant field. The label weights are nonzero and the integer multiplicities are smaller than the characteristic. |
| [Balance](Balance.lean) | netSmall, matchSigns | Matching the two sign fibers of each label builds a single involution on positions. |
| [EventCharge](EventCharge.lean) | ordinateSq, orient, unbalanced | All signs can be chosen relative to one ordinate per represented label. Balance would contradict [noMatching](../p61_scaled_group_20261215/Transfer.lean). |
| [EventForm](EventForm.lean) | faithfulBase, roots, nonzero, witness | Construct roots in the algebraic closure of the fraction field and exclude zero for every compatible choice of signs. |
| [Positions](Positions.lean) | regroup, positions | Sum in the original order by first accounting for all positions of each label. The right word already carries the minus sign. |
| [SeparableRoots](SeparableRoots.lean) | rootSeparable, fieldFinite, fieldSeparable, formMem | The square roots generate a finite separable extension of the rational function field containing the scalar. |
| [PerfectField](PerfectField.lean) | closureKills, noParameterDerivative | In the full algebraic closure every derivation into a module vanishes. This field cannot provide a derivative taking the parameter to one. |

## Boundary of the conclusion

The original fourteen positions determine the signs at one parameter. The theorem works for every generic root choice. It does not require a simultaneous specialization map on the algebraic closure, or even assert that such a map exists. A nonzero algebraic function may still vanish at the selected parameter. [pcc:unverified]

The [geometric argument](../p61_last_coordinate_20261215/DERIVATION.md) still needs a pullback calculation in the smaller separable field and a correspondence between a persistent prefix factor and a signed point identity with the right final sign. In particular this study does not supply the [freshness field](../p61_scaled_group_20261215/LocalInput.lean), the local product congruences or the global form. No new count or cost follows here. [pcc:unverified]

## Reproduction

The [report](REPORT.md) gives commands for [replay](replay.sh) with pinned public dependencies. [Source hashes](sources.sha256) cover the sibling inputs and audit tool. The [prior inventory](../p61_interval_expectation_20261215/PROOF_MAP.md) records the CryptoLean review. The additional Mathlib ingredients include the degree-three irreducibility criterion, the integral closure and reflection of units, separability of binomials, algebraic closure of a fraction field, the adjoin of an intermediate field and the derivation power rule. [pcc:unverified]

The [upstream diagnostic](../p61_interval_rate_20261215/dependencies.log) records an admission in a challenge declaration. The [transitive audit](audit.log) checks for extra axiom dependencies of the local theorems. The [kernel log](kernel.log) lists every replayed module. Running with `--build` stops after hashes, pinned revisions, arithmetic and compilation. The [renderer](render.sh) uses Inkscape, ImageMagick, Pandoc and pdfLaTeX with txfonts. [pcc:unverified]

The [control source](controls.rs) fixes every input. It compares gcd degrees with predicted degrees and checks the residue of each omitted-label product by a separate recurrence. A nonunit residue signals a common factor. This can happen with a nonzero residue for a reducible modulus. The [CSV](controls.csv) retains the zero and nonunit counts separately. All checks use toy polynomials. [pcc:unverified]
