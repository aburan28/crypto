# The global punctured-cube boundary minimum exceeds 1.99

For the cube punctured at 111 let M∂ be the infimum of limiting
budgets for the local and circle tests along sequences in which
some vertex mass tends to zero. We obtain

    1.990001 < M∂ < 1.9980559619682794498962229.

The new lower bound applies to **all supports and arbitrary
positive heavy and light masses** in the reduced problem.
It improves 1.97 from [#8269](https://github.com/isogeny-labs/crypto/pull/8269).
The upper bound comes from the strict local minimum in
[#8280](https://github.com/isogeny-labs/crypto/pull/8280).
The independent rational check here also gives the slightly
weaker upper bound 1.998055961975.

We obtain a second exclusion at **1.998056** outside the
parameter window below. In particular every global boundary
minimizer has all four normalized heavy masses in (.018,.65).
After a possible exchange of the low bits the normalized
light masses satisfy

    l₄ > .081,      l₅ > .070,      l₆ > .011,      l₅ ≥ l₆.

The window still contains points outside the two-percent
neighborhood of [#8306](https://github.com/isogeny-labs/crypto/pull/8306).
We have not shown that every global minimizer is equivalent
to the local root, nor excluded a better interior law with
all seven masses staying positive.

## The reduced problem

We use the classification and attainment results of
[#8266](https://github.com/isogeny-labs/crypto/pull/8266)
and [#8264](https://github.com/isogeny-labs/crypto/pull/8264).
They identify M∂ with an attained minimum in the following
problem, so excluding M=1.990001 proves the strict inequality.

Take the bits of 0 through 6 as real vectors. The heavy vertices
are 0 through 3. The light vertices are 4 through 6. X is a
symmetric heavy probability table. The heavy-to-light block Y
and symmetric light block Z together sum to one. All cells are
nonnegative. Require positive row sums h of X and positive
light marginals l given by column sums of Y plus row sums of Z.
Let D_w and F_w sum X and Y respectively on directed difference
w from the row site to the column site. The costs z for X,Y,Z are

    X_ij²/(h_i h_j D_w),    Y_ij²/(h_i l_j F_w),    Z_ij²/(l_i l_j D_w).

Zero cells cost zero. Positive cells require positive denominators.
Use transpose costs on reverse cross edges. Put d_i=√z_ii,
R_i=Σ_j z_ij and E_i=Σ_j z_ij². Each row sum and each directed
label sum of costs must be at most M, and

    Σ_i d_i²/(1−E_i/(2M²)) ≤ M.                                  (1)

## Exact equations

Write h_a=n_a/S with S=Σ n_a, and l_j=x_j²/Σ x_k² with positive
x summing to one. Letters a,b index heavy sites and j,k light sites.
For j≠k write P(j,k) for all ordered heavy pairs ab with the
same directed difference as jk. Define

    L_jk = Σ_{ab in P(j,k)} √(n_a n_b) [√(z_ab z_jk)+√(z_aj z_bk)],
    L_jj = Σ_a n_a [d_a d_j+z_aj].

The matrix L is symmetric. The three light equations are

    S x_j = Σ_k L_jk x_k.                                         (2)

Indeed √D_w is the sum of √(h_a h_b z_ab) on the heavy label,
and √F_w is the sum of √(h_a l_j z_aj) on the upward label.
Expand the row mass identity l_j=Σ_k Z_jk+Σ_a Y_aj using these
two sums and divide by √l_j. The mixed term from a cross cell
aj and another cell bk occurs exactly when ab belongs to P(j,k),
since v_j−v_a=v_k−v_b. The self terms give the diagonal of L.
Multiplying by S√(Σ x_k²) gives (2). For j<k there are two
parallel pairs each for 45 and 46, and one for 56.

For the heavy equations order the vertical pairs as 01,23,
putting first the pair with the larger smaller-to-larger mass
ratio. Make 0 a heaviest site of its pair. The actual heavy
site at index a is a bitwise XOR shift of a by a common mask
in {0,1,2,3}. Light indices stay fixed. The raw masses are

    (p, p t², 1−p, (1−p)t²w²)

or the same with the last two exchanged. Here p is the first
pair's larger mass divided by the sum of both larger masses.
The two square roots of the ratios are t and tw. This covers
all positive masses with p,t,w in [0,1], allowing either order
in ties. Use actual sites when computing P.

Let r be the smaller index by mass in the second pair, so
r=3 in the first orientation and r=2 in the second. Set y_r=w
and other y_a=1. Put m_a=p on the first pair and 1−p on the
second. Let β_a=1 on indices 1,r and zero elsewhere. Then
n_a=m_a t^(2β_a) y_a². As in #8267 the four identities are

    y_a S = y_a Σ_b n_b d_a d_b + y_a Σ_{b≠a} n_b z_ab
          + (1−m_a)t^(2−2β_a)(Π_{b≠a} y_b)(√(z_01 z_23)+√(z_02 z_13)).   (3)

To see this, expand X_ab=√(h_a h_b z_ab)√D on its label and
multiply the row identity by y_a S/h_a. Both repeated nonzero
labels use all four sites, giving the same mixed coefficient.

**Converse.** Given symmetric nonnegative z passing the cost
tests and satisfying (2),(3) with positive masses, form the two
square-root sums above directly from z. Multiply each summand by
its label sum to form X and Y. Use √(l_j l_k z_jk)√D for Z_jk.
The resulting X and Y label masses are exactly the squares of
the sums. Equations (3) and (2) give the required heavy and light
marginals, hence both normalizations. Costs are unchanged on
positive labels. If a label sum vanishes, the corresponding cells
are zero and dropping any unused costs only helps. Thus the
equations characterize feasibility before the relaxations below.

## Quantitative localization

By [#8270](https://github.com/isogeny-labs/crypto/pull/8270),
at budget at most two, l₄>3/53 and l₅,l₆>1/126.
Exchange the two low bits throughout the original law if
necessary so that x₅≥x₆. Since Σ√l_j≤√3, we may start with
the triangle

    x₄≥1/8,   x₅≥x₆≥3/64,   Σ x_j=1.

This ordering is imposed before choosing the heavy mask.
The mask only reindexes the heavy equations and the links.
No symmetry between light vertices 4 and 5 is used.

The surviving window at 1.998056, with p,t,w as in (3), is

    1/4 ≤ p ≤ 3/4,      5/8 ≤ t ≤ 1,      1/2 ≤ w ≤ 1,
    .209 ≤ x₄ ≤ .611,   x₅ ≤ .631,        x₆ ≥ 5/64.

Indeed the checker uses the higher budget unless the whole
region lies in the window. Its comparisons on x₄ and x₅ use
.21, .61 and .63, rounded inward relative to the displayed
claims. Linear bounds on x extend from triangle vertices.
Every region certified at the higher budget also excludes the
lower one by monotonicity.

The heavy mass bounds follow by checking n_i−.018S>0 and
.65S−n_i>0 at the eight corners in p,t²,w². These expressions
are affine in each variable separately. For the light bounds,
x₅≥(1−.611)/2, and Σx_j²≤.631²+.369² by concentration with
the cap .631. Substitute into l_j=x_j²/Σx_k².

Together with the light completion results of
[#8271](https://github.com/isogeny-labs/crypto/pull/8271)
and [#8274](https://github.com/isogeny-labs/crypto/pull/8274),
we can restrict the search to laws with all three light
loops, both light axis edges and either entire or absent
upward labels. The light edge 56 occurs exactly when heavy
edge 12 occurs in original coordinates. The exclusions here
even allow partial upward labels in their relaxations.

## Cost inequalities

The checker uses left side ≤ right side for each equation.
It has separate slots for 28 loop products d_i d_j, all 21
undirected off-diagonal costs, the two mixed products of (3)
and ten mixed products in (2). All are in [0,2]. It imposes
the seven row bounds and label bounds for the two axes, the
diagonal matching 56, and each repeated upward label. The
latter are a triple directly above the corresponding heavy
sites and two pairs. The links are computed by matching the
changed bits and the source bits on those positions. Other
nonzero labels have only one cell per orientation.

For geometric means impose 2√(ab)≤u a+b/u at the positive
test values in `setup`. Expand the nonnegative squares
(Σ_H d_i−u Σ_L d_j)² at nine values. Weighted Cauchy in (1)
also gives

    (Σ a_i d_i)² + Σ a_i² E_i/(2M) ≤ M Σ a_i².

Use 2qz−q² as a lower bound on each squared cost. The function
`circle` lists the weights and targets q. In particular some
tests weight the outer light sites differently and use a
different target for the three cross cells that go straight up.
Unspecified squared costs have target zero.

For every heavy subset J also use

    Σ_i d_i² + Σ_{i in J} [.075 d_i²−.07(M−R_i)] ≤ M.

Indeed E_i≥R_i²/7. At M the tangent of 1/(1−R²/(14M²)) has
value 14/13 and slope 28/(169M). Multiply by d_i² for d_i²≤.8,
using .8 times that slope below .07. Otherwise E_i≥d_i⁴>.64
already gives the bonus.

### Adaptive strengthening

A short static list of tangent inequalities loses precision
near the upper witness. Here the checker generates additional
inequalities from a trial solution at the center of the region.
They apply at every corner and every interior point. Their
validity does not require an accurate relaxation solution.

Let U be the symmetric matrix of the loop-product slots.
The exact constraint is U=ddᵀ. For any vector a and any
targets q_ij the circle inequality above gives

    aᵀUa + Σ_ij a_i² q_ij z_ij/M
        ≤ M Σ_i a_i² + Σ_ij a_i² q_ij²/(2M).

For the current relaxed U the search applies ten power steps
with row i divided by the trial circle denominator floored
at .4. It normalizes at each step and uses the resulting
direction a in this inequality, with trial costs clipped
to [0,2] as targets. This tends to expose directions poorly
controlled by the original fixed list. In the opposite
direction it tests vᵀUv≥0 for the seven coordinate vectors
after subtracting multiples of a. Those multiples are
proposed by projection in the trial bilinear form. This
keeps the loop products coupled even when the relaxation
is far from rank one.

For each geometric mean slot it also tries the AM tangent
with u near the square root of the ratio of the two trial
costs, clipped to [1/16,16]. Up to seven rounds are used.
Every added constraint is a necessary inequality on actual
costs. All choices and the perturbed simplex dictionaries are
only search aids. The accepted corner bounds use the original
unperturbed rows including these valid inequalities.

### Interpolation near a vanishing ratio

Subdivide a box in p,t,w and a triangle in x. On a region,
replace √(p(1−p)) by (pv+(1−p)/v)/2 with fixed positive v.
This upper-bounds the factor in √(n_a n_b) when a,b belong
to different vertical pairs. Within a pair use m_a exactly.
All right sides are now affine in p, linear in x and separately
convex in t,w by nonnegative coefficients in these two variables.

Draw independent box endpoints with the prescribed means and
independently a triangle vertex with mean x. Right sides can
only increase in expectation. For upper endpoints T,U of t,w
and quarter squared widths e_t,e_w put at each corner

    G=e_t[p+(1−p)U²]+e_w(1−p)t².

Replace S on the left by S−G except in row r, where we subtract
U[G+2e_w(1−p)t²] from wS. Indeed S=1+t²[p+(1−p)w²], so its
expected growth is bounded by the expectation of G by independence
and the variance bounds. For wS use also
E[w³]−E[w]³≤3U Var(w), by expanding about the mean.

This rule is used if either lower ratio endpoint is below 1/4.

### Interpolation away from zero

If both lower endpoints are at least 1/4, draw endpoints to
preserve the means of t²,w² instead of t,w. All n_i and S
are then separately affine. In the heavy row r divide (3)
by w. The mixed factor now contains 1/w, which is convex
as a function of w². Its endpoint expectation is at least
its value at the prescribed mean of w².
The code retains an extra nonpositive correction to the
left side of this row, subtracting 2U e_w(1−p)t²/w at the
corners. It can only weaken the test.

For the other heavy rows bound w by (v+w²/v)/2 with v the
positive midpoint of its interval. For each light link,
√(n_a n_b) uses t to power 0, 1 or 2 and w to power 0 or 1.
Use the corresponding midpoint tangent for each power one,
leave powers zero and two exact, and use the same bound
as before on √(p(1−p)). The resulting coefficients are
separately affine in the squared ratios. This avoids the
variance penalty on S in the region of nearly equal masses.

Each corrected left-minus-right residual thus has expectation
at most the original residual. A common nonnegative combination
strictly positive at all eight times three corners excludes the
whole region. Both children of every split must pass.

### Independent acceptance and replay

The search LP selects seven multipliers at the center, sometimes
relaxing rows near zero to avoid unstable choices. These changes
are absent from verification. At each corner let c₀+c·X be the
negative combination and AX≤b the static inequalities. The
acceptance test with nonnegative prices u checks

    −c₀ > u·b + 2 Σ_j max(0,c_j−(uᵀA)_j).

This suffices by the slot bounds. The simplex search can
use a different cost dual at each corner. Only the seven
equation multipliers must be common. The acceptance routine
reconstructs every dual combination from its inequalities,
independently of the pivot history. It rounds nonnegative
prices to multiples of 10⁻⁹ and treats these rounded prices
as the actual choices. For the coefficients it rounds c and
b upward and A downward with five units of padding after
nearest rounding at this scale. The constant in the objective
is included. There are fewer than 800 constraints, prices
at most 100 and coefficients below 100, so signed 128-bit
accumulation suffices.

Use nearest IEEE binary64 without contraction or fast math.
The simplex values used to select directions, AM parameters
and projections are free binary choices. In particular the
computed vector v after projection is the chosen vector.
The checker bounds the components of a by one, those of v
by four, and the AM parameters and reciprocals by 17.
The equation multipliers are clamped to [0,1]. Midpoint
subdivisions are exact through depth 48. The triangle starts
with denominator 64 and the first split is in p, so even
47 successive triangle splits fit 53 bits.

For the padded calculations, expand each coefficient into
signed products, including the seven-term objective sum.
There are fewer than 200 terms of magnitude below 100,
with fewer than 200 rounding steps per path. For example
the adaptive circle constant uses seven budget terms and
49 squared targets. A heavy constant uses four mass terms
and the three corrections, with at most a factor four for
division by w. The squared-ratio link uses at most three
two-term factors. Only positive single-factor denominators
are needed, treating the dyadic endpoints and midpoints
as exact. These counts include scaling and decimal constant
conversion. The absolute error in scaled units is below
10⁹·200·100·201·2⁻⁵³ < .45. In the constraint array, skipped
zeros are structural or zero products of the chosen directions.
Contributions lost to underflow are negligible even summed
over 800 prices, within the remaining objective padding.
The decimal budgets can therefore be used as written.

## Reproduction and scope

Run `sh replay.sh` with GNU C++17 and GMP on x86-64 Linux.
The four processes cover both heavy orientations and all
four shifts, checking both children of every split. A depth
guard failure is fatal. Our run certified 56,452 terminal regions.
Search counts can vary by machine.
The signed-overflow checker also reconstructs 2,048 asymmetric
tables in the original labels to check the identities and
the two interpolation rules. Those samples are separate
from the continuous exclusion.

The independent `audit.cpp` uses GMP rationals to reconstruct
the witness from [#8276](https://github.com/isogeny-labs/crypto/pull/8276)
in ordered coordinates. It checks all row and label costs and
the circle directly, and verifies the mass conversions.
The initial note gives an alternative fixed-marginal approach.
The successful lower certificate uses the cost equations
and adaptive inequalities in this document.
