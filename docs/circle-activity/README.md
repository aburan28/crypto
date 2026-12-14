# A positive circle price and a unique light completion

Use the reduced punctured-cube problem of
[#8271](https://github.com/isogeny-labs/crypto/pull/8271).
At every global boundary minimizer the circle is tight. Every
circle multiplier in the fixed-table, fixed-direction problem
below is **greater than 1/300000**. The completion is unique
with a quadratic error estimate. We also obtain a threshold
rule deciding every upward label from just the row prices
and the two marginal vectors.

Both axis edges 45 and 46 occur. Thus the only possible missing
light edge is 56, which by #8271 is absent exactly when the
matching heavy diagonal 12 is absent in the original coordinates.

These conclusions concern the attained boundary problem. We
do not prove uniqueness of the heavy data, the trial direction
or the global law. The interval remains 1.97 < M∂ < 1.998055961974.

## Variables and two numerical exclusions

Take the three-bit vertices 0 through 6, using real directed
differences w_ij. The heavy square H consists of 0 through 3
and the light triangle J of 4 through 6. A reduced law has a
symmetric heavy table X with positive row sums h of total one,
upward table Y, and symmetric light table Z. The combined light
row sums l of Yᵀ and Z are positive with total one. Write D_w
and F_w for label sums of X and Y respectively. Costs z on
the three blocks are

    X_ab²/(h_a h_b D_w),   Y_aj²/(h_a l_j F_w),   Z_jk²/(l_j l_k D_w)

with a,b heavy and j,k light. Use symmetric costs, with zero
cells at absent denominators. Put s_w=√D_w, d_i=√z_ii,
E_i=Σ_k z_ik² and e_i=E_i/(2M²). The constraints at budget M
are row and directed label sums of costs ≤M, and

    C = Σ_i d_i²/(1−e_i) ≤ M.

The native certificate below tests necessary conditions at two.
Its main conclusion for every passing law is

    min_{j in J} d_j < .98 s_0.                                  (1)

A second test excludes the simultaneous absence of 01, 23 and
45. Either axial direction can be called vertical by exchanging
the low bits. Hence both axial heavy labels are present at every
passing law, and #8271 fills both light edges at every minimizer.

## The fixed problem

Fix a minimizer, M=M∂, X and x_j=√l_j. Keep all heavy costs.
Vary light loop roots, unordered light edge costs and cross
costs nonnegatively under the preceding constraints. Maximize

    f = Σ_{j,k} x_j x_k s_{w_jk} √z_jk
        + Σ_w (Σ_{aj:w_aj=w} √(h_a l_j z_aj))².

By #8271 the objective is concave in these variables and the
minimum-budget law achieves its maximum one. All light loops
are positive, each supported heavy difference fills its light
edge, and every occupied upward label is full. Also s_0>0.

Delete cells forced to zero by zero remaining row or label
capacity and drop the corresponding constant constraints.
The zero label has slack because C strictly dominates its
cost. Zeroing all free cells makes C strictly smaller since
the light loops were positive. Consequently sufficiently small
positive free variables give strict feasibility. Ordinary convex
duality gives finite nonnegative row, label and circle prices,
with complementary slackness. Equivalently the reference point
maximizes f minus priced constraints on the nonnegative domain
with e_i<1. This form allows directional tests on a whole empty
label without assuming differentiability there.

## A quantitative multiplier bound

Let λ_i be row prices and γ the circle price. Work locally in
cost coordinates at positive cells. On a light loop stationarity
gives

    l_j s_0/(2 d_j) = λ_j + γ B_j,
    B_j = 1/(1−e_j) + z_jj²/[M²(1−e_j)²] ≤ 6.

Every positive light edge has derivative Z_jk/z_jk and each
positive cross cell has derivative Y_aj/z_aj by expanding its
label square. Both derivatives dominate λ_j. Multiplying by
costs and summing at j, counting the loop derivative twice to
recover Z_jj, gives

    l_j ≥ λ_j R_j = λ_j M

by complementary slackness, where R_j is the row cost. Take j
from (1). Using M>1.97 from
[#8269](https://github.com/isogeny-labs/crypto/pull/8269) and
l_j>1/126 from [#8270](https://github.com/isogeny-labs/crypto/pull/8270),

    γ > (1/1.96 − 1/1.97)/(6·126) > 1/300000.

Thus C=M. This argument also rules out all zero-price optima
at these fixed data without requiring every row to be tight.

## Stability and uniqueness

Let z' be any feasible competitor with X and x fixed. With sums
on light rows including all seven destinations, we have

    1−f(z') ≥ γ Σ_j d_j²/[2M²(1−e_j)²] Σ_i (z'_ji−z_ji)².       (2)

Indeed along the line in the optimization variables starting at
the maximizer, the priced objective has nonpositive right slope.
Concavity bounds f by its directional tangent, including on
empty labels where the contribution is homogeneous in costs.
The row and label constraints lie above their tangents. For the
circle term at site j use the global lower bound

    2t d'_j − t²(1−e'_j),        t=d_j/(1−e_j).

This is exact through first order at the reference. Subtracting
the tangent leaves at least t² times the row squared distance
divided by 2M². For the loop use

    v⁴−u⁴−4u³(v−u) = (v²−u²)² + 2u²(v−u)².

Drop the nonnegative heavy remainders. Complementary slackness
and feasibility give (2). Every variable appears with positive
weight. In particular the optimum is unique even allowing unused
labels, and the unweighted sum of these squared distances is at
most 2400000 (1−f(z')) / min_j d_j². The dependence on the
reference loop sizes is explicit.

There is also a comparison when x changes. For another global
minimizer with the same X and unit direction x', its matrix K'
has eigenvector x' at eigenvalue one. By #8270 all remaining
eigenvalues are at least −1/√2. Hence the left side of (2)
is at most (1+1/√2)(1−⟨x,x'⟩²) by orthogonal decomposition.
Thus the costs at the two optima are controlled by the angle
between their directions, with the same reference weights.

## Upward support from seven row prices

For each upward label w use only its cells remaining after
forced-zero deletion. Define

    T_w = Σ_{aj:w_aj=w} h_a l_j/(λ_a+λ_j),

with a zero denominator giving infinity and an empty sum zero.
Then **the label is occupied exactly when T_w>1**.

For an empty label its own price is zero. The energy variation
at the missing costs is second order. Arbitrary nonnegative
directions y on that label therefore give

    (Σ √(h_a l_j y_aj))² ≤ Σ (λ_a+λ_j)y_aj.

Weighted Cauchy with its equality direction makes this equivalent
to T_w≤1. On an occupied label all cells are positive. Put
c_aj=√(h_a l_j) and A=Σ c_aj√z_aj. Stationarity gives

    c_aj A/√z_aj > λ_a+λ_j

since the priced energy derivative on light row j is strictly
positive. The sum of c_aj² divided by the left sides is one,
proving strictness. In particular any slack heavy row and slack
light row must meet on an occupied label. This criterion uses
the fixed-problem prices. It does not determine them in advance.

## Native exclusion certificate

The replay adapts the aggregate relaxation and integer verifier
of [#8267](https://github.com/isogeny-labs/crypto/pull/8267).
We restate the inputs to specify precisely what is verified.
Raise M to two. Use the heavy ordering in which 01,23 are the
vertical pairs with larger smaller-to-larger ratio first and
0 heavier than or tied with 1. Use unnormalized masses

    n = (p,pt²,1−p,(1−p)t²w²)

or the last two swapped. Then h=n/S with S=Σ n and p,t,w in
[0,1]. Let r index the smaller site in the second pair under
this convention, y_r=w, other y_i=1. Put m_i=p on 01 and
1−p on 23, β_i=1 on sites 1,r and zero elsewhere. For this
certificate only renormalize the light vector x to sum one and
write N=Σ x_j². Define cross sums A_a=Σ_j z_aj, B_j=Σ_a z_aj.

The first four residuals are left minus right in

    y_i S = y_i Σ_b n_b d_i d_b + y_i Σ_{b≠i} n_b z_ib
          + (1−m_i)t^(2−2β_i)(Π_{b≠i} y_b)
            (√(z_01 z_23)+√(z_02 z_13)).

This follows by expanding s_w=Σ √(h_a h_b z_ab) on each
heavy label in the row identities and multiplying by y_i S/h_i.
The fifth residual uses

    NS ≤ N Σ_a n_a A_a + Σ_{a,j} n_a x_j² d_a d_j
       + 2 Σ_{j<k} x_j x_k Σ_{ab parallel to jk} √(n_a n_b z_ab z_jk).

Indeed Σ h_a A_a≥Σ Y_aj by Cauchy on each upward label
with distinct destinations. Expand the rest using Z. Count
each matching heavy edge once, using for 56 the actual diagonal
with coefficient increased to the larger of the two diagonal
mass factors. Bound √(p(1−p)) above by (pv+(1−p)/v)/2
for the fixed positive v chosen per region.

In AXIS mode impose zero on the three costs z_01,z_23,z_45
and use only the first five residuals. The pair ordering only
reflects the square, so it preserves this absence.

In LOOP mode to exclude failure of (1) add six residuals

    (.98 Σ_a n_a d_a − S d_j) B ≤ 0,
    j in J,   B in {d_j, Σ_a d_a/4}.

These tests retain the products of heavy and light roots even
when the marginals are far from uniform.

### Static constraints

Use 51 slots in [0,2] for the 28 root products, nine internal
edge costs, seven cross sums and seven mixed square roots in
the preceding residuals. Impose Σ A_a≤Σ B_j, the row bounds
and the two joint axis bounds. Bound twice a geometric mean
by u times one cost plus the other divided by u. For the
diagonal mixed root use the sum of heavy diagonal edge costs
as an upper bound on the selected one and also cap the mixed
root at one by its label bound. Include the expanded squares
(Σ_H d_i−u Σ_J d_j)²≥0. The loops in setup list all parameters.

Weighted Cauchy in C gives for each weight vector b

    (Σ b_i d_i)² + Σ b_i² E_i/(2M) ≤ M Σ b_i².

Use the tangents 2qz−q² for z², choosing the same target q
on all three upward costs of each heavy row and zero on the
reverse costs. For every heavy subset I also impose

    Σ d_i² + Σ_{i in I} [.075 d_i²−.07(M−R_i)] ≤ M.

Indeed E_i≥R_i²/7. The tangent of 1/(1−R²/(14M²)) at M
has value 14/13 and slope 28/(169M). For d_i²≤.8 the slope
times d_i² is below .07. Otherwise E_i≥d_i⁴>.64 suffices.

### From corners to the continuum

Partition the mass box and the light simplex. Draw independent
endpoints of each mass interval with prescribed means, and two
independent vertices of the current light triangle with mean x.
Polarize every quadratic in x using these two draws. This is
exact in expectation and gives 8 times 6 corner tests. Let T,U
be upper endpoints for t,w, let a,b be one quarter of their
squared widths, and put

    G=a[p+(1−p)U²]+b(1−p)t².

Growth of S in expectation is bounded by the expectation of G
by independence and the variance bounds. In the first five
left sides replace S by S−G, except for wS where the correction
subtracted is U[G+2b(1−p)t²] since the third-moment excess is
at most 3U times the variance. Right sides increase in expectation
by separate convexity and affinity in p. In each new residual
subtract 2G since every product d_a B≤2 and each n_a increases
in expectation. Thus all corrected residuals have expectations
at most their true values.

For each region a single nonnegative multiplier vector combines
the residuals. A floating simplex search proposes prices only.
At every corner write the negative combination as c₀+c·q on
slots q. With static inequalities Aq≤b and prices u≥0 the
independent acceptance test is

    −c₀ > u·b + 2 Σ_i max(0,c_i−(uᵀA)_i).

This proves impossibility in the whole region by expectation.
Prices use units 10⁻⁹. Round c,b up and A down with two units
of padding after nearest rounding. Structural static zeros
are exact. Signed 128-bit accumulation suffices with at most
640 rows and prices and coefficients bounded by 100. Treat the
clamped multipliers and positive AM parameters as their binary64
values. Endpoints are dyadic through depth 48. As in #8267,
each expanded coefficient has fewer than 200 terms bounded by
100 each with under 200 rounding operations including summation.
The extra six rows each contribute at most four mass monomials
and a variance correction per coefficient. The scaled error
is below 10⁹·200·100·201·2⁻⁵³ < .45 with negligible subnormal
error. Contraction is disabled. An uncertified region at the
depth limit fails the run.

Run `sh replay.sh` with GNU C++17 on 64-bit Linux. The replay
checks the exclusions independently of the multiplier search.
It also compares the residuals and interpolation bounds against
direct label sums on 1,024 asymmetric samples per mode, with
the relevant edges removed in AXIS. Samples are separate from
the continuous proof.
The analytic argument, including the cited reductions, requires
paper review. The initial note records the starting calculation.
