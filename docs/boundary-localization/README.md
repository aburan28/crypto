# Localizing the global punctured-cube boundary minimum

For the cube punctured at 111, let M∂ be the infimum of limiting
budgets for the row, directed difference and circle tests as at
least one vertex mass goes to zero. We obtain

    1.998 < M∂ < 1.9980559619682794498962229.

The lower bound improves [#8315](https://github.com/isogeny-labs/crypto/pull/8315).
The upper bound is the strict local minimum of
[#8280](https://github.com/isogeny-labs/crypto/pull/8280).
This leaves a gap smaller than .000056. We have neither proved
global optimality of that law nor ruled out a better interior law.

## Surviving parameters

Use the reduction to the heavy square and light triangle and
equations (2) and (3) of [#8308](https://github.com/isogeny-labs/crypto/pull/8308).
The four heavy masses are h=n/S where S=Σ n_i and

    n=(p,pt²,1−p,(1−p)t²w²)

up to the two orders on the last pair and the four XOR shifts.
The light masses are l_j=x_j²/Σ x_k² for positive root shares
summing to one. Exchange the low bits of all sites to arrange
x₅≥x₆ before choosing the heavy chart.

Every reduced law passing at H=1.998056 now lies in

    7/16 ≤ p ≤ 9/16,     7/8 ≤ t ≤ 1,      13/16 ≤ w ≤ 1,
    5/16 ≤ x₄ ≤ 1/2,     x₅ ≤ 29/64,       x₆ ≥ 1/8.

In particular, for every boundary minimizer,

    .133 < h_i < .348,    l₄ > .24,    l₅ > .15,    l₆ > .038.

The previous heavy interval was (.018,.65). For the new bounds
check n_i−.133S and .348S−n_i at the eight corners in p,t²,w².
Each expression is affine separately. Also x₅≥(1−x₄)/2≥1/4.
All root shares are between 1/8 and 1/2, so their sum of
squares is at most (1/2)²+(3/8)²+(1/8)² by concentration.
Substitution gives the light bounds. The balance exclusion
of #8315 still applies. The remaining window extends outside
the two-percent neighborhood of the local solution.

## Two budget levels on one cover

Start from the box p∈[1/4,3/4], t∈[5/8,1], w∈[1/2,1]
and the triangle x₄≥13/64, x₅≥x₆≥5/64 used in #8315.
This contains all candidates at H by #8308. All eight heavy
charts are checked, with zero cells allowed.

Use budget H for the entire list of necessary cost inequalities
AX≤b. The nonconstant variables X comprise 28 products of loop
square roots, 21 off-diagonal costs and 16 geometric means.
As in #8315 they lie in [0,2]. For a box not wholly inside
the new window, prove exclusion at H. Inside the window it
suffices to exclude L=1.998. Membership is checked at every
triangle vertex and at the interval endpoints.

The [scaling argument](initial.md) lets us take the constant
slot as r=1 for H or r=H/L for L. In the latter case X consists
of the scaled slots, still bounded by H. This works for every
support. In particular the circle denominators are unchanged,
and scaling the loop products preserves positive semidefiniteness.

At each of the 24 corners take the negative of a nonnegative
weighted sum of the seven corrected left-minus-right residuals.
Write it as c₀r+c·X. The seven weights are common across the box.
For each corner it suffices to find nonnegative prices u with

    −c₀r > u·b + 2 Σ_j max(0,c_j−(uᵀA)_j).

This makes the negative sum strictly negative. The right hand
side is nonnegative since every cost inequality has nonnegative
right hand side. Thus a corner passing at r=1 passes at H/L as
well, even when other corners use the scaled comparison directly.
The code uses exact integer cross multiplication by 1998056
and 1998000. The work on a box is accepted only after every
corner passes.

The interpolation proof of #8315 applies with the entire constant
column multiplied by r. Independently choose endpoints matching
the means of p,t²,w² and a triangle vertex with mean x. The mass
terms S and Sx_j are separately affine. Divide the small-site
equation of the second pair by w and interpolate 1/w by its
upper chord in w². The additional nonpositive correction on the
left scales with r. For a remaining factor y=t or w use
(v+y²/v)/2 at the positive midpoint v. For √(p(1−p)) use
(pv+(1−p)/v)/2 at the chosen positive v. These bounds increase
the right sides in expectation. Consequently the mean corrected
residuals of a passing law are nonpositive, contradicting the
strict corner inequalities. The finite strict cover also rules
out a limiting budget L by compactness of the bounded slots
and closed parameter boxes.

## Implementation and verification

The static constraints, adaptive circle tangents, geometric
mean inequalities and signed loop directions are from #8315.
Each added inequality depends on H and the chart, independently
of the box. At a split keep small lists in full. For larger lists
keep dynamic rows with price above 10⁻⁷ in an improving center
solve, then restore the parent's rows after both children return.
Discarding valid inequalities can only weaken the relaxation.
Up to 24 rounds are available near the smallest boxes. Solver
perturbations and the choices of rows have no role in acceptance.

The verifier uses the independent padded integer comparison
from #8315. With binary64 round-to-nearest and contraction disabled,
choose the directions as actual binary numbers. Clamp the equation
weights to [0,1]. Round the cost prices to multiples of 10⁻⁹,
and round coefficients outward with five units of padding after
nearest rounding. The bounds of #8315 apply unchanged to the
unscaled coefficients. The box begins at depth four with endpoints
of denominator at most 128. At most 46 halvings keep every endpoint
exact. For each coefficient the earlier bound of 200 terms below
100 in magnitude with at most 200 operations per path gives less
than .45 scaled units of error. The extra ratio is applied only
after integer accumulation. With fewer than 800 rows, prices and
coefficients bounded by 100, 66 columns and a final multiplier
below two million, even the sum of all deficit penalties fits in
signed 128-bit arithmetic.

Run `sh replay.sh` with GNU C++17 and GMP on x86-64 Linux.
The native cover requires both children at every split and aborts
on depth exhaustion or signed overflow. The separate rational
audit checks the mass bounds and samples the scaling identities.
The 2,048 original-label and interpolation checks are additional
tests. Neither set of samples replaces the continuous cover.
