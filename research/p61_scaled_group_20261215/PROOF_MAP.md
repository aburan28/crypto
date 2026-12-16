# Normalization of projected interval events

The [interval family](../p61_interval_targets_20261215/TargetFamily.lean) supplies actual tables at nonzero scales. The earlier [local record](../p61_last_coordinate_20261215/Slots.lean) asked for a group interpretation as well as local factors. The results here remove the group assumptions and bound a sample without any local factors. All four modules use the namespace `CommonCurve`. [pcc:unverified]

| Module | Declarations | Scope |
|---|---|---|
| [ScaleLaw](ScaleLaw.lean) | slopeBack, back, backXY, backNe | The inverse scaling map is additive and preserves nonzero points. The proof includes infinity and the vertical-line case. |
| [Normalized](Normalized.lean) | normalized, normalXY, normalNe, faithful | Off-curve inputs map to infinity. The [square equations](../p61_last_coordinate_20261215/Compare.lean) ensure sample entries use the affine branch. A fixed label and a recovered ordinate determine the last letter. |
| [Transfer](Transfer.lean) | one, totalBack, commonSums | Apply the homomorphism to the [equality of restricted table sums](../p61_interval_targets_20261215/TrueCollisions.lean). The sample belongs to the image of a selected set, so a representative exists. |
| [Transfer](Transfer.lean) | signMap, reflect, noMatching | A projected sign pairing lifts through the injective letter map at a fixed nonzero scale. This contradicts membership in the residual set. |
| [LocalInput](LocalInput.lean) | tagInj, fiberCap, supportCap | The [prefix cancellation](../p61_last_coordinate_20261215/Prefix.lean) and [sign encoding](../p61_last_coordinate_20261215/Signs.lean) prove a cap of 8,192 per parameter. Summing retains a factor for the number of occupied parameters. |
| [LocalInput](LocalInput.lean) | Factors, assemble, geometry, bound, population | Supply the remaining local polynomial data to recover the [multiplicity bound](../p61_last_coordinate_20261215/PopulationLink.lean). Two Hasse predicates and the rate record also enter the [population result](../p61_setup_cost_20261215/Families.lean). |

## Dependencies and limits

The exclusion of pairings and the per-parameter bound are separate conclusions. The latter needs only the group equality, faithfulness, fixed labels and square equations. The former has no implication for the number of permanent factors without a theorem relating those factors to identically paired signs. No step assumes that different scales yield different projected events. [pcc:unverified]

The new geometry theorem fits the splitting premise of [the prior cost interface](../p61_interval_targets_20261215/ExactClock.lean) with the original curve as the group. This study does not import the clock proof or supply its remaining hypotheses. The local degree constraints, factor congruence, permanent count, vanishing and freshness still need witnesses. Rates, prices and measured phase costs remain separate questions. [pcc:unverified]

## Reproduction and trust

The [source manifest](sources.sha256) pins the sibling inputs and audit script. See the [prior inventory](../p61_interval_expectation_20261215/PROOF_MAP.md) for the CryptoLean review. The main Mathlib dependencies are the affine group law for Weierstrass curves, preservation of finite sums by an additive homomorphism, and cardinality lemmas for finite images. The [upstream diagnostic](../p61_interval_rate_20261215/dependencies.log) lists an admission in the challenge declaration. The [transitive audit](audit.log) checks the local theorems for dependence on any extra axiom. The [kernel log](kernel.log) records the four modules replayed. [pcc:unverified]

The [Rust controls](controls.rs) recompute the affine coordinate identities independently of Lean. They deliberately include cases where changing the scale sign fixes the normalized ordinate. The negative control divides by the wrong power and must fail exactly when the ordinate is nonzero and the squared scale differs from one. They do not test the group law or enumerate the large interval tables. [pcc:unverified]

Follow [the report](REPORT.md) to run [replay.sh](replay.sh). Its `--build` option stops after the hashes, pinned revisions, arithmetic and Lean build. The full replay also checks the axiom audit and kernel output. To rebuild the PDF and figure, use [render.sh](render.sh) with Inkscape, ImageMagick, Pandoc and pdfLaTeX with txfonts. [pcc:unverified]
