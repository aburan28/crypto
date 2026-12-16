# No triangular prism passes the local and circle tests

**Every symmetric probability law on the six prism values with
positive endpoint masses fails at budget two.** This closes the
intermediate range between [#8253](https://github.com/isogeny-labs/crypto/pull/8253)
and [#8254](https://github.com/isogeny-labs/crypto/pull/8254).
The exclusion is computer-assisted and uses both earlier results.

Thus orbit 13 of [#8250](https://github.com/isogeny-labs/crypto/pull/8250)
cannot occur as the values modulo torsion on a rank-three axis
of a supercritical complex ratio maximizer. The one-label example
in that note did not impose the circle inequality. This result
does not exclude the other 13 orbits, larger supports, or every
rank-three image.

## Domain and assumptions

The six endpoints are three affinely independent bases with an
independent bit direction. Let q be a symmetric probability table,
m_x its positive row masses, and s_w the mass of difference w.
For y−x=w put

    z_xy = q_xy²/(m_x m_y s_w),    d_x = √z_xx,
    R_x = Σ_y z_xy,                 E_x = Σ_y z_xy².

Absent labels cost zero. We use the necessary inequalities from
[#8252](https://github.com/isogeny-labs/crypto/pull/8252),

    R_x ≤ 2,      Σ_{xy of difference w} z_xy ≤ 2,
    Σ_x d_x²/(1−E_x/8) ≤ 2.                                     (1)

In each pair i call the heavier endpoint H_i and the other L_i.
Order the pairs so the square roots of light-to-heavy ratios
satisfy 1≥u₀≥u₁≥u₂>0. Bit i of the mask specifies the bit of
H_i. Reflecting all bits lets us fix the last bit to zero.
Ties can be broken arbitrarily.

By #8253 a surviving law must have u₂²<1/7 and u₁²<3/5.
By #8254 it must have u₀²>1/100. We check the larger closed box

    3/32 ≤ u₀ ≤ 1,    0 ≤ u₁ ≤ 25/32,    0 ≤ u₂ ≤ 25/64

subject to the ordering. All four masks use the same box.

## Affine dependence on the normalized heavy masses

Let p_i=m_{H_i}/Σ_j m_{H_j}. Put n_{H_i}=p_i,
n_{L_i}=p_i u_i² and S=Σ_x n_x=1+Σ_i p_i u_i². Then m=n/S.
For i≠j let B_ij be the geometric mean of the two within-pair
flip costs z_{H_i L_i}, z_{H_j L_j}. Let G_ij be the geometric
mean of the two same-bit costs between pairs i and j. These
link like weights for agreeing orientations, opposite weights
otherwise. Define

    T_x = Σ_y n_y d_x d_y + Σ_{y≠x} n_y z_xy.

The following are exact identities.

    S       = T_{H_i}     + Σ_{j≠i} p_j u_i u_j (B_ij+G_ij),
    u_i S   = u_i T_{L_i} + Σ_{j≠i} p_j u_j     (B_ij+G_ij).     (2)

Indeed √s_w is the sum of √(m_x m_y z_xy) at difference w.
Multiply by one summand, divide by m_x, and sum over y.
The stays and direct squares give T_x/S. Products of distinct
summands for nonzero differences have coefficient
√(m_{H_i}m_{L_i}m_{H_j}m_{L_j})/m_x. Multiply through by S,
and additionally by u_i on the light row. This gives (2).

## One set of six multipliers per region

A region is a triangle in p times a box in u. At fixed u the
six residuals (left minus right) are affine in p. The right
sides are separately convex in the three nonnegative u variables
since all monomials have nonnegative coefficients. Their linear
interpolation from the eight box corners therefore bounds them
from above.

For the left sides take independent endpoint-valued random
variables U_j with means u_j. If the box has upper endpoints b_j
and widths w_j, write e_j=p_j w_j²/4 and g=Σ e_j. Then

    E[S(U)] − S(u) ≤ g,
    E[U_i S(U)] − u_i S(u) ≤ b_i (g + 2e_i).

For j≠i use independence and Var(U_j)≤w_j²/4. For j=i use
E[U_i³]−u_i³=E[(U_i−u_i)²(U_i+2u_i)]≤3b_i Var(U_i).
Subtract the displayed bounds from the corresponding left sides
at each corner. This preserves affine dependence on p.

Consequently the true residual vector dominates the interpolation
of the corrected residuals at **24 corners**. If one nonnegative
six-vector l gives a strictly positive dot product with every
corrected residual for every admissible cost vector, (2) is
impossible throughout the region. The multipliers l must be
common to the corners. The proofs of positivity at individual
corners may use different combinations of the cost inequalities.

## Static cost inequalities

Use 42 auxiliary variables, all in [0,2] by (1). They are the
21 symmetric products d_x d_y, 15 off-diagonal costs z_xy,
three B_ij and three G_ij. Impose the linear local bounds of (1)
and the inequalities 2√(AB) ≤ aA+B/a for each geometric mean
using several positive a. A diagonal product d_x d_y uses the
two stay costs as A,B. We only need a relaxation containing the
actual auxiliary vector.

For each prefix J in heavy-then-light order use the cut

    Σ_x d_x² + Σ_{x in J} [0.09 d_x² − 0.085(2−R_x)] ≤ 2.

As in #8254, E_x≥R_x²/6 and the tangent at 2 gives
1/(1−R_x²/48)≥1.09−0.1(2−R_x). Multiply by d_x² if it is
at most 0.85. Otherwise E_x≥d_x⁴>0.85² already gives a factor
above 1.09. This proves the cut by (1).

## Search and verification

Run `sh replay.sh` here with GNU C++17. This replays the
intermediate range only. The two input proofs have their own
replays in docs/prism-dual and docs/prism-limits in their
respective PRs.

An outer linear program searches for l. At each corner the
inner program maximizes the negative weighted residual over the
same cost polytope. A failed check supplies a candidate cost
vector to constrain the next outer search. The inner program
reuses its simplex basis. On small boxes there is also a direct
search using the entrywise minima of the corrected rows. Both
paths require the same verification of all original corners.

If the search fails, split a scale interval or bisect an edge of
the mass triangle. The verifier requires both children. Tightening
the box using the order constraints preserves ordered points.
Branches without ordered interior may be omitted since the finite
union of accepted closed regions covers the interior and hence
its closure. Reaching the depth guard without a certificate fails
the run. A reference run certified 462, 164, 209 and 264 regions
for masks 0 through 3. Counts can vary with the search.

### Why numerical optimization does not decide acceptance

For a corner let c₀+c·x be the negative weighted residual.
Against Ax≤b the checker takes integer-rounded nonnegative
prices y at scale 10^9. It verifies

    −c₀ > y·b + 2 Σ_j max(0,c_j−(yᵀA)_j),

interpreting prices in real units. This implies strict negativity
on [0,2] under the inequalities. The code rounds c and b up
and A down, then uses signed 128-bit sums. Only the original
constraints enter this check. Perturbations of the search copy
and approximate outer cuts need not be correct.

The common l consists of the actual finite binary64 components
clamped to [0,1]. Similarly a in each geometric mean test is
the actual positive binary64 value chosen by the code. With
IEEE round-to-nearest and contraction disabled the two-unit
padding after nearest rounding at scale 10^9 exceeds coefficient
errors. The dyadic parameter endpoints remain exact through
depth 42. Each objective coefficient sums six products with
weights at most one. Expanding each row uses fewer than 100
elementary operations on terms of magnitude at most 10,
including the variance corrections. Even summing absolute
errors through cancellation gives less than 10^−11 per
coefficient (unit roundoff 2^−53, at most 600 operations and
no amplification by factors above one in the weighted sums).
Static coefficients use only small rational constants and a
single reciprocal with 0.01<a<100. The scaled errors are below
0.02 units. Zeros skipped in the static matrix are structural.

Separately the checker constructs 256 asymmetric probability
tables, groups their directed differences, verifies (2) before
correction, and checks the interpolation direction numerically.
These tests do not enter the dual proof.
