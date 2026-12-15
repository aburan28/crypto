# A two-sided boundary estimate and a limit of aggregation

For the local and circle tests on the binary cube without 111,
let M∂ be the infimum of limiting budgets when some site mass
goes to zero. We obtain

    1.95 < M∂ < 1.998055962.

The lower bound is computer-assisted. The rational example also
improves the unrestricted upper bound. The earlier interval was
(1.92, 1.99805597). We give an explicit obstruction to reaching
1.97 using only the aggregate constraints below. The exact minimum
and whether the interior improves it remain open.

## Reduced problem

By [#8266](https://github.com/isogeny-labs/crypto/pull/8266)
and [#8264](https://github.com/isogeny-labs/crypto/pull/8264),
M∂ is attained in the reduced problem on a coordinate square and
a translated triangle. We use their classification and compactness
results. This makes exclusion at M=1.95 sufficient for strictness.

Use the bits of 0 through 6 as real vectors. The heavy sites are
0 through 3, the light sites 4 through 6. X is a symmetric heavy
probability table. The heavy-to-light block Y and the symmetric
light block Z have combined total one. Entries are nonnegative.
Require positive row sums h of X and positive light marginals l,
the column sums of Y plus row sums of Z. Write D and F for sums
by directed difference within X and Y respectively.

The costs z on X,Y,Z are respectively

    X_ij²/(h_i h_j D_w),    Y_ij²/(h_i l_j F_w),    Z_ij²/(l_i l_j D_w)

for difference w from i to j. Transpose cross costs for reverse
edges. Zero cells cost zero and positive cells require positive
denominators. Put d_i=√z_ii, R_i=Σ_j z_ij, E_i=Σ_j z_ij².
Every row sum R_i and directed label sum of costs is at most M,
and

    Σ_i d_i²/(1−E_i/(2M²)) ≤ M.                                 (1)

## Keeping the full light triangle

Write C_i for the cross cost sum in heavy row i and B_j for the
cross cost sum at light site j. In the lower-bound proof retain
these seven numbers, with Σ C_i=Σ B_j. Let b be total mass of Z.
Then

    1 ≤ Σ_i h_i C_i + b.                                          (2)

The contribution to the weighted sum on each upward label is
Σ Y_ij²/(l_j F_w)≥F_w by Cauchy since destinations are distinct.

Use the heavy ordering of #8266. Pair vertically as 01,23 with
the first pair having larger or equal smaller-to-larger mass
ratio. Orient so 0 is heavier than or tied with 1. The raw
masses n are

    (p, p t², 1−p, (1−p)t²w²)

or the same with the last two swapped. Normalize by S=Σ n_i.
All parameters lie in [0,1]. Reordering by reflections preserves
horizontal and vertical parallelism. Light edges 45,46 share
vertical and horizontal labels respectively. Edge 56 matches
one heavy diagonal, which may change under reflection.

Let j be the smaller site of the second pair, breaking ties as in
the parametrization. Put y_j=w and other y_i=1. Let m_i be p on
the first pair and 1−p on the second. Put β_i=1 on the smaller
site of each pair, zero elsewhere. Thus n_i=m_i t^(2β_i) y_i².
For each heavy i use

    y_i S = y_i Σ_k n_k d_i d_k + y_i Σ_{k≠i} n_k z_ik
        + (1−m_i)t^(2−2β_i)(Π_{k≠i} y_k)(√(z_01 z_23)+√(z_02 z_13)).   (3)

Here k ranges over heavy sites. Indeed √D is the sum of
√(h_i h_k z_ik) on a heavy label. Multiply by the summand for ik
to recover X_ik, then sum on row i and multiply by y_i S/h_i.
Both mixed products use all four vertices.

Take x_j proportional to √l_j on the light sites, normalized by
Σ x_j=1. Write N=Σ x_j². Multiplying (2) by SN and expanding
√D as before gives

    SN ≤ N Σ_i n_i C_i + Σ_{i,j} n_i x_j² d_i d_j
       + 2 Σ_{j<k} x_j x_k Σ_{ab parallel to jk} √(n_a n_b) √(z_ab z_jk). (4)

Here i,a,b are heavy indices and j,k are light. Each matching
heavy edge is counted once. For 56 use the actual mixed product
with the matching diagonal but bound its mass coefficient above
by the larger of the two possible square roots. This is
√(p(1−p)) times t in orientation zero and times one in the
swapped orientation. Everywhere in (4) replace √(p(1−p)) by
(pv+(1−p)/v)/2 with one positive v fixed per region.

## Linear constraints independent of masses

Use slots for the 28 products d_i d_j, six heavy and three light
edge costs, seven cross sums and seven mixed products. All lie in
[0,2]. Impose the row bounds and both joint axis-label bounds.
Each geometric mean is bounded using 2√(ab)≤u a+b/u with the
positive test values in `setup`. For the uncertain diagonal use
the sum of the two heavy diagonal costs in place of the chosen
cost on the right. Also bound its mixed product by M/2 using the
joint label inequality. Expand the nonnegative squares
(Σ_H d_i−u Σ_L d_j)² for the nine listed values of u.

Weighted Cauchy in (1) gives for any weights a

    (Σ a_i d_i)² + Σ a_i² E_i/(2M) ≤ M Σ a_i².

Lower-bound each squared cost by 2qz−q². The function `circle`
uses one target q for the three cross cells of a heavy row and
zero on reverse cells. It tests equal and unequal weights on
the two outer light sites. The code lists all weights and targets.

For each heavy subset J also impose

    Σ_i d_i² + Σ_{i in J} [.075 d_i²−.07(M−R_i)] ≤ M.

Indeed E_i≥R_i²/7. The tangent of 1/(1−R²/(14M²)) at M
has value 14/13 and slope 28/(169M). Multiply by d_i² when
d_i²≤.8, using .8 times that slope below .07. Otherwise
E_i≥d_i⁴>.64 gives the required bonus directly.

## Continuous certificate

Test the four left-minus-right residuals of (3) and the one
of (4). Subdivide a box in p,t,w and a triangle in x. Draw
independent box endpoints with the prescribed means. Draw two
independent vertices X',X'' of the small triangle, each with mean
x. Replace x_j² by X'_j X''_j and 2x_j x_k by
X'_j X''_k+X'_k X''_j. This preserves expectations exactly.
There are eight box corners and six unordered vertex pairs.

All right sides weakly increase in expectation by separate
convexity in t,w and affinity in p. For upper endpoints T,U of
t,w and e_t,e_w equal to one quarter of the respective squared
interval widths, set at each corner

    G=e_t[p+(1−p)U²]+e_w(1−p)t².

Subtract G from S on the left in (3) for i≠j and in (4) before
multiplication by the polarized N. For i=j subtract
U[G+2e_w(1−p)t²] from wS. Indeed the growth in S is at most
the expectation of G by the variance bounds and independence.
For wS use also E[w³]−E[w]³≤3U Var(w) by expanding about the mean.
Thus each corrected residual in expectation is at most its true
value. A common nonnegative combination strictly positive at
all 48 tests excludes a region.

The center LP only selects the five multipliers. At each test
write their negative combined residual as c₀+c·X and the static
constraints as AX≤b. With nonnegative prices u the independent
integer acceptance check is

    −c₀ > u·b + 2 Σ_j max(0,c_j−(uᵀA)_j).

This suffices by the slot bounds. Prices are quantized in units
of 10⁻⁹, c and b rounded up and A down, with two units of padding
after nearest rounding. Signed 128-bit accumulation uses at most
640 constraints, prices at most 100 and coefficients below 100.
Static zeros skipped by the verifier are structural.

As in #8266 take the clamped multipliers and positive AM test
parameters as exact binary64 values. Dyadic endpoints are exact
through depth 48. In the displayed coefficient formulas including
the five-term combination, expanding sums gives fewer than 200
terms per coefficient of absolute size at most 100, each with
fewer than 200 rounding steps including summation and scaling.
Here all mass coordinates and multipliers are at most one, the
AM factors and reciprocals below 17. The absolute error in scaled
units is below 10⁹·200·100·201·2⁻⁵³ < .45, within padding.
Subnormal errors are negligible at this scale. Search failures
trigger subdivision and the depth guard fails closed.

## Why aggregation alone cannot certify 1.97

At M=1.97 take uniform h. Prescribe heavy costs on every loop,
axis edge and diagonal respectively as

    s=.372,   f=.624,   g=.016.

These come from X entries s/4, f/8 and g/16. Each row sums to
1/4 since s+f+g/4=1. Use x proportional to (1,.6,.6).
Prescribe light loop costs (.174,.027,.027), axis costs .722
and diagonal cost .710. Take B=(.340,.498,.498) and give each
heavy site cross costs B/4, so every C_i=.334.

The row maxima and axis sums are 1.97 and the cross total in
one direction is 1.336. Direct substitution in (1) gives a sum
below 1.963. The implied internal mass is

    b = [√(.372·.174) + .72(√(.372·.027)+√(.016·.710)/4)
         + 1.2√(.624·.722)] / 1.72.

Bounding the four radical contributions before their .72 or 1.2
multipliers by (.254,.100,.026,.671) from below gives b>.666,
so (2) holds. This satisfies the aggregate relaxation even with
the exact mixed products and circle inequality.

Yet no Y realizes these data. For each light j let ρ_j be its
internal row sum in Z divided by l_j. Cauchy on Y at that site,
whose incident upward labels are distinct, gives

    l_j(1−ρ_j)² ≤ (1−b) Σ_i h_i z_ij.

At site 4, ρ_4=√(.372·.174)+.6√(.624·.722)<.66.
The left side exceeds .067 and the right is below .029.
Thus retaining the individual cross constraints is a concrete
way to strengthen the argument.

## Upper witness and replay

Use the symmetric integer matrix W in [check.cpp](check.cpp)
in the original bit ordering. Divide every cell touching the
triangle once by 10¹³. Normalize the heavy block by its total
and the upward and triangle blocks together by their joint total.
The exact check uses the equivalent cancellation of these scales
and computes labels directly from the three coordinates. All
bounds at 1.998055962 are strict. Recovery by scaling the light
blocks as in [#8263](https://github.com/isogeny-labs/crypto/pull/8263)
therefore gives the strict upper bound.

Run `sh docs/triangle-budget/replay.sh` with GNU C++17, 64-bit
long, GMP C++ headers and IEEE binary64 in nearest mode without
contraction or fast math. Four processes check both orientations
and all four quarters of the p interval. The replay also tests
25 positive lifts with exact fractions and independently checks
the identities and interpolation direction on 1,024 asymmetric
laws by direct vector labels. Those samples do not enter the
continuous proof. Region counts can vary with the search.
