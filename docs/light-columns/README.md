# Individual light rows push the boundary minimum above 1.97

For the cube punctured at 111, let M∂ be the infimum of limiting
budgets for the local and circle tests along sequences with at
least one vanishing vertex mass. We prove

    1.97 < M∂ < 1.998055962.

The lower bound is computer-assisted. The upper bound is the
rational example in [#8267](https://github.com/isogeny-labs/crypto/pull/8267).
That note gave a lower bound of 1.95 and an example showing why
an aggregate cross-cost test alone cannot exclude 1.97.

Here each of the three light rows has its own equation. The same
five pairs of parallel edges account for the internal light mass
and the cross cells sharing a label. This gives an exact reduction
and a certificate with 24 corner tests per region. The exact
minimum and the comparison with interior laws remain open.
The lower bound applies only to the boundary.

## The reduced problem

We use the classification and attainment results of
[#8266](https://github.com/isogeny-labs/crypto/pull/8266)
and [#8264](https://github.com/isogeny-labs/crypto/pull/8264).
They identify M∂ with an attained minimum in the following
problem, so excluding M=1.97 proves the strict inequality.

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

## Continuous exclusion at M=1.97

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

### Interpolation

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

This suffices by the slot bounds. It uses the original constraints,
independently of the simplex dictionary. Prices are quantized in
units of 10⁻⁹, c and b rounded upward and A downward with two units
of padding after nearest rounding. Signed 128-bit accumulation
has fewer than 800 constraints, coefficients below 100 and prices
at most 100. Skipped static zeros are structural.

As in #8267 use IEEE binary64 in nearest mode without contraction
or fast math. Treat the clamped multipliers and positive AM test
parameters as exact binary values. Endpoints are dyadic through
depth 52. For the displayed coefficients including the seven-term
combination, expansion gives fewer than 200 terms per coefficient
of magnitude at most 100, with fewer than 200 rounding steps per
path including summation and scaling. All mass coordinates and
multipliers are at most one and AM factors and reciprocals below
17. The absolute error in scaled units is bounded by
10⁹·200·100·201·2⁻⁵³ < .45, within padding. Subnormal errors
are negligible at this scale.

Run `sh docs/light-columns/replay.sh` with GNU C++17. The
signed-overflow sanitizer replay certified 55,172 regions here.
The four processes cover both orientations and all four shifts.
Search counts can vary. Hitting the depth guard fails the run.
The separate audit constructs 2,048 asymmetric laws and computes
difference labels directly in three coordinates to check the
equations and interpolation. These samples do not establish the
continuous cover.
