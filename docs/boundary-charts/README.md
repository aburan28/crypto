# Seven of eight heavy charts are excluded at 1.998056

In the punctured-cube boundary reduction of
[#8325](https://github.com/isogeny-labs/crypto/pull/8325),
put the surviving square at sites 0 through 3. Order the light
masses by swapping the two low bits on both layers if necessary,
so l₅≥l₆. At budget H=1.998056 every passing reduced law satisfies

    h₁/h₀ < h₂/h₃ < 1.

In particular this holds for every boundary minimizer, since
[#8280](https://github.com/isogeny-labs/crypto/pull/8280)
gives a smaller upper witness. The only possible chart is the
second order with shift three. We do not prove uniqueness within
that chart or improve the budget lower bound here.

## Coordinates

Use the same hypotheses and costs as #8325, including arbitrary
support. The heavy probability block is X. The cross and light
blocks Y and Z together sum to one. Their row masses are the
row sums h of X and l of [Yᵀ Z]. Write l_j=x_j²/Σ x_k² for
positive shares with sum one. Take the heavier endpoint of the
more balanced heavy pair first, comparing pairs 01 and 23 by
smaller-to-larger mass ratio. Write h in chart order as n/Σ n_i
with

    n=(p, pt², 1−p, (1−p)t²w²)

or with the last two entries exchanged. Chart position a denotes
actual heavy site a XOR the chosen shift. This is indexing only.
The directed difference equations use the cross links for the
actual sites. The inherited window is

    31/64 ≤ p ≤ 33/64,     31/32 ≤ t ≤ 1,     15/16 ≤ w ≤ 1,
    3/8 ≤ x₄ ≤ 7/16,       x₅ ≤ 13/32,        x₆ ≥ 3/16.

Number the eight charts by four times the exchange flag plus the
shift. We exclude charts 0 through 6 at H. In chart 7 the actual
heavy sites in order are 3,2,1,0, so h₂/h₃=t² and h₁/h₀=t²w².
If t=1 we could start instead at site 2, using shift two with
no exchange. If w=1 we could start at site 0, using shift zero
with exchange and replacing p by 1−p. Both choices stay inside
the window and contradict the exclusions. This proves both
strict inequalities.

## Cover certificate

Begin with the heavy box above times the triangle with vertices
(6,5,5), (6,7,3), (10,3,3) divided by 16. It enforces the share
ordering and lower bounds. Skip a subtriangle only if all three
vertices exceed the same inherited upper cap. Otherwise both
children of every split must pass unless the entire region
already has a strict certificate.

Use the mass equations (2) and (3) of
[#8308](https://github.com/isogeny-labs/crypto/pull/8308)
and the cost relaxation of #8325. Here narrow is always false.
The constant slot is one and the only cover budget is H.
There are 65 nonconstant slots V in [0,2], with necessary cost
inequalities AV≤b. The loop square tests, weighted circle
tangents and geometric mean bounds are independent of the
mass parameters at fixed chart and budget.

At all 24 corners take a common nonnegative combination of the
seven corrected equations. For its negative residual c₀+c·V,
the verifier requires nonnegative cost prices u with

    −c₀ > u·b + 2 Σ_j max(0,c_j−(uᵀA)_j).

This implies strict negativity. Only u may vary by corner.
Independently sample endpoints matching the means of p,t²,w²
and a triangle vertex with mean x. As in #8325 divide the
small-site row of the second pair by w. Use the upper chord of
1/w in w² and positive-parameter upper bounds (v+y²/v)/2
for first powers of ratios y and (pv+(1−p)/v)/2 for √(p(1−p)).
The other mass terms are separately affine and the extra
left-side correction is nonpositive. Thus expected corrected
residuals are nonpositive for any passing law, contradicting
the strict corner inequalities.

Starting at depth 51 a failed test can also retry without
inherited cuts. Search perturbations, pivot choices and the
precision of the proposed directions play no role in accepting
a region. The integer check uses the same outward five-unit
padding on the 10⁻⁹ grid and signed 128-bit sums as #8325.
The coefficient formulas and magnitude bounds are unchanged.
Depth starts at 26 and is capped at 70. With initial denominator
at most 64, 44 bisections and one midpoint fit within 53 bits.

## Remaining chart and verification

To compare chart 7 with the two-percent theorem of
[#8289](https://github.com/isogeny-labs/crypto/pull/8289),
undo the shift and swap the low bits on both layers. The reference
indices in chart order are 3,1,2,0,4,6,5. The exact GMP audit
reconstructs mass intervals from the twenty supported entry
floors of #8280. For each rounded reference mass r in the audit
it checks that [.98001r−10⁻⁸,1.01999r+10⁻⁸] lies in the actual
two-percent interval. This conversion does not establish that
the remaining chart lies inside those intervals.

Run `sh replay.sh` with GNU C++17 and GMP on x86-64 Linux.
The script requires seven continuous exclusions, the exact
conversion checks and 2,048 original-label and interpolation
tests. The sampled tests are separate from the cover.
