# Proof map for the interval targets

The [table interface](../p61_word_energy_20261215/Model.lean) requires coverage of restricted outputs and allows additional targets. The [family](../p61_word_energy_20261215/Assemble.lean) takes one table for each scale. This study constructs those tables over a prime field. It imports the pinned [count definition](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/v2/lean/ECDLPv2/L109_CountChallenge.lean) directly. The [source hashes](sources.sha256) cover project inputs, the public dependency manifest and the historical control data. [pcc:unverified]

The shared knowledge base executable was unavailable. The [earlier inventory](../p61_interval_expectation_20261215/PROOF_MAP.md) records the CryptoLean review. The key Mathlib tools are canonical representatives in ZMod, point constructors and negation for affine Weierstrass curves, list prefixes of a finite tuple, the least element of a set of naturals, and cardinalities of finite sets. [pcc:unverified]

| Module | Conclusion | What to check |
|---|---|---|
| [RangeLabels](RangeLabels.lean) | intervalCard, intervalMem | Labels 1 through h cast without wrapping. The P-61 and 503 examples check the two cutoff inequalities. |
| [TargetScale](TargetScale.lean) | scale, scaledElliptic | The inverse divides by the two powers of the nonzero scale. The factor on the discriminant is the twelfth power. |
| [RootPredicate](RootPredicate.lean) | rootIff | Use a canonical reduced frame with no prefix. A positive finite set cardinality means a generic ordered word exists. |
| [ChordWords](ChordWords.lean) | block_card, chordWords | At the second position the word rule blocks the first letter and its opposite. The later block has cardinality at most two. |
| [SignedPoints](SignedPoints.lean) | pointInj, signedChords | Letter coordinates give actual affine points. Equal abscissae imply equality up to sign. Every allowed partial sum stays nonzero. |
| [TargetTable](TargetTable.lean) | actual, covered | Pull the nonzero sum back to the original affine target type. The scaled target passes the exact root test. |
| [TargetFamily](TargetFamily.lean) | fixedZero, targetCount, targetSum | Nonzero scales preserve the indicator for lifts at zero. The number of successes counts affine targets, without weighting by the number of words. |
| [TrueCollisions](TrueCollisions.lean) | outputIff, collisionSet, residualSet | Equality of table outputs is equivalent to equality of scaled sums on the restricted language, preserving both sets of ordered pairs. |
| [ExactClock](ExactClock.lean) | emptyCap, joint | Bind the root inputs to the clock used by the family cost theorem. The per-input ceiling holds even on a zero answer. |

## Reading the conclusions

The [earlier price theorem](../p61_setup_cost_20261215/Synthesis.lean) quantifies over a general table. Here the specialization uses a table whose output is the inverse scaling of the sum on every allowed word. The seed is an arbitrary supplied affine point. The only uses of a default are the zero scale and totalizing the output map on words with zero sum. The sampled scales are taken from the [nonzero set](../p61_lift_mean_20261215/Cubics.lean). [pcc:unverified]

The discriminant and signed chord results do not identify a common group representation across scales or prove the local [splitting hypotheses](../p61_last_coordinate_20261215/Slots.lean). The cost statement also uses two Hasse estimates, supplied conditional success rates and [price bounds](../p61_interval_population_20261215/Charges.lean). It gives no certificate that a particular implementation incurs those prices. There is no verification here of a particular key, a group order, a generator, a P-61 instance of all hypotheses or the Dickson query in #5289. [pcc:unverified]

The abstract clock has a constant uniform in encoded length. The P-61 specialization bounds the number of symbols by five times 61 plus five separators. With no prefix the length quotient on division by 42 is at most seven. The bound of 128 times the constant is a ceiling on a single query. It supplies neither a numerical runtime nor a speedup factor. [pcc:unverified]

## Checks and trust

The [earlier diagnostic](../p61_interval_rate_20261215/dependencies.log) detects an admission in the upstream challenge declaration. The root proof uses the proved zero-count criterion. The cost proof depends on the separately proved solution through [FamilyRate](../p61_interval_rate_20261215/FamilyRate.lean). The [main audit](audit.log) and [collision audit](collisions.log) inspect transitive dependencies of the local results, with no extra trusted declarations. The [replay script](replay.sh) runs the kernel checker on both groups. The [kernel log](kernel.log) records the first eight modules. [pcc:unverified]

The [control](controls.rs) uses two independent finite descriptions of the 24 signed multiplicity vectors. It also runs three relaxed word tests. The consequence for the two small curves uses the published [CSV](../p61_interval_m7_20261215/interval.csv). Its [original source](../p61_interval_m7_20261215/interval_control.cpp) checks existence of a positive-label word separately from whether the least string uses zero. The historical group computation was not rerun. Different vectors may yield identical sums. The later chord restrictions can only remove possibilities. [pcc:unverified]

The [report](REPORT.md) gives the replay commands. The option `--build` checks hashes, pinned revisions, arithmetic and compilation. To regenerate the PDF and chart, use [render.sh](render.sh) with Inkscape, ImageMagick, Pandoc and pdfLaTeX with txfonts. [pcc:unverified]
