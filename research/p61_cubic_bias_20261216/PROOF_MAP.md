# Proof map for the cubic character estimate

Start with [the three-page report](REPORT.pdf) or its [source](REPORT.md). The results are in the namespace **CubicBias**. The nine modules through **CubicEstimate** and **SquareRoot** use only Mathlib and each other. The remaining four connect those estimates to the earlier interval family. [pcc:unverified]

## The polynomial argument

| Source | Declaration | Check |
|---|---|---|
| [CharacterCount](CharacterCount.lean) | signsPower, traceExact, traceCounts | Euler's criterion on one sign and an exact identity using all three classes. Nonzero cubics have at most three distinct roots. |
| [LeadingDegrees](LeadingDegrees.lean) | atomNe, atomDegree, leadingDistinct | Check the degree and recover the index from its residue and quotient. The assumption $2A+3\le p$ keeps the two intervals disjoint. |
| [DistinctSum](DistinctSum.lean) | sumNe, sumDegree | Select the maximum degree among nonzero coefficients and check that the leading coefficient survives. |
| [WeightedJets](WeightedJets.lean) | jetDegree, jetFormula | Induct on ordinary derivatives. The polynomial identity holds even for $k>em$ and at roots of the cubic. |
| [Constraints](Constraints.lean) | annihilate | Subtract inputs giving equal coefficient arrays. Above the chosen width every coefficient is zero. |
| [JetOrder](JetOrder.lean) | countOrder | Apply the derivative criterion with index $T-1$. Positive integers below $T<p$ remain nonzero. Sum multiplicities using the root multiset. |
| [Auxiliary](Auxiliary.lean) | colValue, vanish, signBound | Evaluate the polynomial identities on one nonzero sign, where cancellation of $f(x)^k$ is valid. Obtain $T N_s\le A-1+p(B-1)+3(p-1)/2$. |
| [SquareRoot](SquareRoot.lean) | squareRoot | For primes $p\ge10^4$, take $B=\lfloor\sqrt p/5\rfloor$, $A=10B^2$, $T=2B-1$. Both signs together give $\lvert S\rvert+1\le8\lfloor\sqrt p\rfloor$. |
| [CubicEstimate](CubicEstimate.lean) | bias | Independently specialize the sign bound at $A=1048576,B=256,T=511$ to get $240(\lvert S\rvert+1)\le p-1$ when $p\ge32^7$. |

The method uses the dimension and multiplicity ideas associated with [Stepanov](https://doi.org/10.1070/IM1969v003n05ABEH000834). Only bibliographic metadata was available for that paper. [Tao's account](https://terrytao.wordpress.com/2014/05/02/the-bombieri-stepanov-proof-of-the-hasse-weil-bound/) discusses a square-field argument. The univariate construction above works directly over prime fields. No claim of priority or of the sharp Hasse constant is intended. Mathlib supplies the [derivative test](https://github.com/leanprover-community/mathlib4/blob/56a005855ea17e0b0958f73ec801ae140b0a1679/Mathlib/Algebra/Polynomial/FieldDivision.lean) and [quadratic character facts](https://github.com/leanprover-community/mathlib4/blob/56a005855ea17e0b0958f73ec801ae140b0a1679/Mathlib/NumberTheory/LegendreSymbol/QuadraticChar/Basic.lean). [pcc:unverified]

## What enters the population result?

1. [LiftMargin](LiftMargin.lean) applies **bias** to both monic cubics in [labelSum](../p61_lift_mean_20261215/Mean.lean). With $b\ne0$ and nonzero labels the mean number of lifts is at least $119h/120$. The [first moment](../p61_interval_moments_20261215/Moments.lean) translates this into a lower bound on the total weight for a [Family](../p61_word_energy_20261215/Assemble.lean). [pcc:unverified]
2. [Fluctuation](Fluctuation.lean) uses **squareRoot** instead, for a two-sided error bound on the total over all scales. No independence across labels is assumed. Both lift estimates count both ordinates when they differ. [pcc:unverified]
3. [WeightedPopulation](WeightedPopulation.lean) specializes to a nonsingular primary curve and [Inputs](../p61_interval_targets_20261215/TargetFamily.lean) with a seed, $32\le h$, $h^7\le p-1$, $p<(h+1)^7$, $b\ne0$ and no field root of $X^3+aX+b$. The [residual bound](../p61_signed_extensions_20261216/ProjectedCount.lean) on natural counts transfers to the rational entries of the same list. Its mean is at most $229376h^7$. The weight is positive and the ratio of capacity to weight is at most 12 before any downstream rates are supplied. [pcc:unverified]
4. [P61Population](P61Population.lean) uses the [verified inputs](../p61_signed_extensions_20261216/P61Bound.lean) for the [canonical test curve](https://github.com/isogeny-labs/crypto/blob/9d0a20851c505a849f9aa4d7b7fb0bd2ce7782d6/docs/curves/testbed/testbed.json), slug **icv1-fp61-tm813574577-a3b71255**. The declarations **error**, **precision** and **setupRatio** have no open inputs. The numerator bound $16\cdot420\cdot1518500249$ gives an error at most $0.000004426$ in the mean after division by $2^{61}-2$. [pcc:unverified]

**Conditional step.** The declaration **prepared** takes a [Rates record](../p61_setup_cost_20261215/Preparation.lean) for conditional matrix and exit probabilities of at least one half on each model. For any such record it provides the [population](../p61_interval_population_20261215/Population.lean) with inverse acceptance at most 12. The count does not establish those downstream probabilities for an implementation. The exact seven-sum query of [#5289](https://github.com/isogeny-labs/crypto/pull/5289), preprocessing, failed queries, witness checks, relation collection, linear algebra, verification and a cold comparison with matched rho remain outside this proof. [pcc:unverified]

## Reproducibility

Keep the siblings listed in [sources.sha256](sources.sha256) together. From this directory, run the two commands at the end of [the report](REPORT.md). The lake manifest pins the public dependencies in the compiler package. With those packages installed, [replay.sh](replay.sh) checks both hash lists, runs the two Rust programs, builds the thirteen modules and compares the [audit](audit.log) and [kernel](kernel.log) outputs byte for byte. Adding **--build** skips the last two comparisons. The [upstream diagnostic](../p61_interval_rate_20261215/dependencies.log) notes a separate admission. The transitive audit rejects dependencies on it. The [render script](render.sh) uses Inkscape, ImageMagick, Pandoc and pdfLaTeX for the optional figures and PDF. [pcc:unverified]

[controls.rs](controls.rs) counts square roots and checks powers. It derives coefficient matrices from the recurrence, finds one nonzero solution per sign, expands the polynomial and divides by each required linear factor three times. The negative control takes $f=X^3$ and $A=(p-1)/2$. The two columns $X^{p+(p-3)/2}$ and $f^{(p-1)/2}$ coincide at this first excluded width. [pcc:unverified]

[evaluation.rs](evaluation.rs) computes characters by repeated multiplication and detects repeated roots by discriminant. It uses direct derivative formulas and evaluates the three constraint polynomials at 35 distinct points. Evaluation preserves the rank because each degree is below 35. The two programs independently check the sorted ranks per field, with two systems at 82, two at 84 and six at 86. Both reproduce [the same CSV](controls.csv). A zero system count means that only the character enumeration and class counts are tabulated for that field. [pcc:unverified]
