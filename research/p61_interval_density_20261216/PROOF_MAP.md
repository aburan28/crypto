# From signed lifts to distinct targets

Read [the report](REPORT.md) or [the PDF](REPORT.pdf) first. Start with the statements at the end of [P61Density.lean](P61Density.lean). They specialize to the public test curve **icv1-fp61-tm813574577-a3b71255** in the [curve record](https://github.com/isogeny-labs/crypto/blob/9d0a20851c505a849f9aa4d7b7fb0bd2ce7782d6/docs/curves/testbed/testbed.json), using the [verified inputs](../p61_signed_extensions_20261216/P61Bound.lean) for $h=420$. No matrix, exit rate or quoted group order enters the statements. [pcc:unverified]

## What is being counted?

For a prime $p$ let $N=p-1$. For each nonzero scale $u$, [support](TargetTotal.lean) counts the original affine targets satisfying the [positive seven-sum predicate](../p61_interval_targets_20261215/TargetTable.lean). The definition sets the unused value at zero to zero. The query uses representatives from 0 through $h$ and its own ordered [chord conditions](../p61_interval_targets_20261215/RootPredicate.lean). The smaller language used in the proof omits zero and excludes opposite pairs. [pcc:unverified]

The denominator $n$ includes the point at infinity. The mean fraction $\sum_u S_u/(Nn)$ thus describes a uniform choice of scale and group point with infinity counted as unsuccessful. A bound on this fraction does not imply the same bound for a specified point, or for each individual scale. The frequency statement counts scales with $dS_u\ge n$ and allows the qualifying targets to vary with $u$. [pcc:unverified]

## Proof dependencies

| Module | Declarations | Main step |
|---|---|---|
| [FiberBound](FiberBound.lean) | fiberBound | Use coverage and [split](../p61_word_energy_20261215/Energy.lean) before bounding the word count. Retain the linear coefficient $2k-5040$. Handle the empty support directly. |
| [ScaleTotals](ScaleTotals.lean) | totalLetters, liftFloor, sharp | Translate the [interval population lift estimate](../p61_cubic_bias_20261216/LiftMargin.lean) and [P-61 error](../p61_cubic_bias_20261216/P61Population.lean) to the integer alphabet sizes. |
| [ProductTangent](ProductTangent.lean) | tangent | Use the seven truncated factors of [J](../p61_word_energy_20261215/Growth.lean). The slope sums products omitting one factor. The decreasing case caps the leading factor before induction to avoid charging a drop twice. |
| [MassFloor](MassFloor.lean) | massJ, massCap, massFloor | Clip the line below at zero, bound it above by the product and by its value at $2h$, then lower-bound the sum using the lift mean. |
| [OrderDensity](OrderDensity.lean) | orderLimit, ordersP61 | Use [primaryTrace](../p61_lift_mean_20261215/PointTrace.lean) and the proven cubic estimates to bound $n$. |
| [TargetTotal](TargetTotal.lean) | supportEq, pointwise, sumResidual | Apply the local inequality to the [actual tables](../p61_interval_targets_20261215/TargetFamily.lean) at nonzero scales. Sum their residual counts with multiplicity. |
| [GroupedBounds](GroupedBounds.lean) | allSum, countSum | Sum the inequalities. For the frequency result charge a fixed cap to each qualifying scale and apply the threshold elsewhere. |
| [SumTangent](SumTangent.lean) | aggregate, threshold | Substitute the table, clipped tangent and cap into the two finite sums. |
| [TargetDensity](TargetDensity.lean) | density, frequency | Apply the family estimates to any [Inputs](../p61_interval_targets_20261215/TargetFamily.lean) with nonsingular primary curve. |
| [P61Density](P61Density.lean) | mean, density, frequency, distinct | Specialize with the unrounded total residual estimate. The last statement exposes the exact finite filter and the minimum cardinalities. |

## Checking the arithmetic

Let $q$ be the reference width, $8\le q\le h$. Put $V=J(q)$ and $L=qJ'(q)$, with the derivative taken on the polynomial before truncation. The integer mass in Lean is $q^7$ times the following quantity. [pcc:unverified]

$$M(f)=(h/q)^7\max(0,V+L(f/h-1)).$$

It is at most both $J(f)$ and $C=(h/q)^7(V+L)$ when $0\le f\le2h$. If the lift mean is at least $(1-\epsilon)h$, then the mean mass after division by $q^7$ is at least $F=(h/q)^7(V-\epsilon L)$. Write $R_*$ for an upper bound on the mean residual and $n_*$ for the order bound. With $t=2k-5040$, the two lower bounds in the report follow from [pcc:unverified]

$$\frac{\sum S_u}{Nn}\ge\frac{tF-R_*}{k^2 n_*},
\qquad \frac{G}{N}\ge\frac{d(tF-R_*)-k^2 n_*}{dtC}.$$

| Quantity | Family | Public P-61 |
|---|---:|---:|
| $q$ | 32 | 420 |
| $\epsilon$ | $1/120$ | $5/(420\cdot10^6)$ |
| $R_*$ | $229376h^7$ | $229376\cdot420^{14}/(p-1)$ |
| $n_*$ | $5h^7/4$ | $p+12148001992$ |
| $k$ for the mean | 752470 | 252665 |
| $k$ for the frequency | 1500000 | 430000 |
| $d$ | 12500000 | 800000 |

The family assumes $32\le h$, $h^7\le p-1$, $p<(h+1)^7$, nonzero constant coefficient, a seed affine point, no rational cubic root and nonsingularity. The family inverse density rounds up to 3,064,938 in the [integer check](bounds.csv). The theorem uses the slightly weaker round number 3,065,000. For P-61 the count uses $p=2^{61}-1$ and the [residual total](../p61_signed_extensions_20261216/P61Bound.lean). The mean lower bound rounds down to 8,450,262,998,127. [pcc:unverified]

## Controls and replay

[controls.rs](controls.rs) enumerates words over alphabets of sizes 0 through 12 in steps of two, with opposite letters obtained by toggling the low bit. At the second step the first letter is also excluded. Later the additional exclusions are 0 and 1. A separate recurrence checks the word counts. The two output maps are the sorted word and the sum of the letters weighted by position modulo seven. Joint counts by output and multiset determine the paired subtotal. The [CSV](controls.csv) records failures when dropping the residual for the actual count and the growth bound respectively. Both bounds with the residual pass all six choices of $k$ on all fourteen rows. [pcc:unverified]

[bounds.rs](bounds.rs) checks every $8\le q\le64$, $q\le h\le128$ and $0\le f\le2h$, plus all 841 lift counts at $q=h=420$. It recomputes the two conclusions with checked integer products. At P-61 it rounds the residual allowance upward to the next millionth to stay within 128 bits. The Lean proof keeps the exact value. [pcc:unverified]

Use [the replay script](replay.sh) after fetching the pinned packages as in the report. Keep the sibling paths in [sources.sha256](sources.sha256). The script checks both hash manifests, reproduces both CSV files, builds all ten modules and checks the [axiom audit](audit.log) and [kernel log](kernel.log). The [upstream diagnostic](../p61_interval_rate_20261215/dependencies.log) concerns an admission in a separate statement. The audit rejects dependencies on it. The optional [render script](render.sh) uses Inkscape, ImageMagick, Pandoc and pdfLaTeX. [pcc:unverified]

**Prior work.** [Kaarelson v2, section 5.3](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/v2/paper.pdf) uses energy over isomorphic models and bounds coverage through Cauchy–Schwarz. Here the earlier [word argument](../p61_word_energy_20261215/REPORT.md), [residual estimate](../p61_signed_extensions_20261216/REPORT.md) and [lift correction](../p61_cubic_bias_20261216/REPORT.md) yield explicit constants by retaining the word count in the permutation term and summing the linear bound. The [fixed Dickson question](https://github.com/isogeny-labs/crypto/pull/5289), query cost, relation independence and cold comparison with matched rho remain open. [pcc:unverified]
