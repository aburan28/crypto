# The square-face limit of the punctured cube

Let M□ be the infimum of limiting budgets as the three vertices above
a coordinate face lose all their mass and the four vertices of the
face retain positive limiting masses. For the local and circle tests,

    1.92 < M□ < 1.99805597.

The lower bound is specific to this limit. The upper bound also
improves the unrestricted witness in
[#8262](https://github.com/isogeny-labs/crypto/pull/8262).

We give an **exact variational formula** for M□. Allowing the three
light masses to vanish at different rates gives the same infimum as
allowing arbitrary fixed positive ratios. The key operation copies
the light triangle into the square to preserve rare difference
denominators. The numerical optimum, its attainment in the reduced
problem and the comparison with the unrestricted infimum remain open.
We do not cover limits in which a fourth site also loses all its mass.

## Tests and the reduced problem

Use the three bits of 0 through 6 as real vectors, with the high bit
distinguishing square vertices 0–3 from triangle vertices 4–6.
Permuting coordinates covers each intact coordinate face. For a
symmetric probability table q with positive row masses m_i, let s_w
be total mass of directed difference w=v_j−v_i. Write

    z_ij=q_ij²/(m_i m_j s_w),    R_i=Σ_j z_ij,    E_i=Σ_j z_ij².

Absent labels cost zero. The tests at budget M>0 are

    R_i ≤ M,   Σ_{ij of difference w} z_ij ≤ M,
    Σ_i z_ii/(1−E_i/(2M²)) ≤ M.                                  (1)

Use the following three nonnegative blocks as variables.

* X is a symmetric 4 by 4 probability table with positive row sums h.
* Y is a 4 by 3 cross block, and Z is a symmetric 3 by 3 triangle
  block. The column sums of Y plus the row sums of Z form a positive
  probability vector l. Thus the entries of Y and Z together sum to one.

Let D_w be the sum of X on a within-layer difference w, and F_w
the sum of Y on an upward difference. Require Z_ij=0 whenever its
D_w vanishes. Use the following reduced costs, with zero at zero cells.

    square      X_ij² / (h_i h_j D_w)
    triangle    Z_ij² / (l_i l_j D_w)
    upward      Y_ij² / (h_i l_j F_w)

Transpose the upward costs for downward edges. Apply (1) unchanged,
including both layers in each within-layer label sum.

**Formula.** M□ equals the infimum of M in this reduced problem.
Here the original infimum can equivalently use liminf of budgets,
by passing to subsequences. The formula concerns the abstract
probability tests and makes no geometric realization claim.

### Comparable masses and recovery

Write ε for the sum of the three light marginals. If each light
marginal divided by ε has a positive limit, take subsequential limits
of the square block, the cross block divided by ε and the triangle
block divided by ε. These give X,Y,Z. The powers of ε cancel in
each positive reduced cost. A vanishing D_w forces the corresponding
Z entries to vanish by boundedness of their costs. At a disappearing
label, assigning zero gives a lower bound on subsequential costs.
Thus the reduced array passes at the limiting budget by monotonicity
and continuity. The denominators in (1) are at least 1/2 on passing
tables. Budgets stay positive by the rank bound of #8262.

Conversely, normalize the symmetric array with blocks X, tY, tYᵀ, tZ
by its full sum for t>0. The light mass ratios are exactly l. The
row and label factors of t cancel as above. Missing within-layer
labels stay absent by the support condition on Z. All costs converge
to the reduced ones, so every strictly larger budget works for all
sufficiently small t. This proves recovery even when some reduced
inequalities are tight.

### Arbitrarily separated scales

Now allow l to vary with the sequence, even toward the boundary.
For each original table use Y and Z equal to the actual cross and
triangle blocks divided by ε. Add the **unscaled** triangle block
to the corresponding upper-left 3 by 3 part of the square, identifying
i with i−4. Call the resulting square X' and its total τ. Take
X=X'/τ. Every within-layer difference is preserved under copying,
so D_w=s_w/τ exactly. Also τ→1 and the new raw square row sums h'_i
differ from the original heavy m_i by O(ε).

The reduced triangle costs are exactly τ times the original costs.
Each reduced upward cost equals its original cost times τ m_i/h'_i
for its heavy source i. These estimates are uniform in the smallest
light mass. On the square the reduced cost is τ (X'_ij)²/(h'_i h'_j s_w).
If δ=X'_ij−q_ij then 0≤δ≤ε and q_ij≤X'_ij≤s_w, giving

    0 ≤ ((X'_ij)²−q_ij²)/s_w ≤ 2δ

on every present label. The heavy marginals stay bounded below, so
all changes in cost are o(1), even on disappearing labels. Thus any
bounded convergent sequence of passing budgets produces reduced
tables passing at any strictly larger budget eventually. Together
with recovery this proves the formula. It does not assert that one
fixed choice of l attains the infimum.

## Lower bound from separate traces

We exclude the reduced problem at M=1.92. The proof adapts the
trace method of #8262 to the two layers. Define symmetric matrices

    P_ij=X_ij/√(h_i h_j),       Q_ij=Z_ij/√(l_i l_j).

For P use the unit vector √h, the two centered bit functions in
normalized coordinates and the remaining one-dimensional space.
The centered functions are multiplied pointwise by √h and their
span is taken orthogonally to √h. The first vector has eigenvalue
one. Let a be the trace on the centered plane and u the last diagonal
entry in this orthogonal splitting. Let d be the maximum of zero
and a/2 minus the Rayleigh quotient of each standardized bit.
For Q put b=√lᵀ Q √l, the total of Z, and c=tr Q. Write

    T=1+a+u,    H=1+a²/2+u²+2d²,    L=b²+(c−b)²/2,
    A=(1−a/2+d)/4,     s=D_0,     S=M−3+a+b.

Summing diagonal squares in adapted orthonormal bases yields
‖P‖²_HS≥H and ‖Q‖²_HS≥L. In the centered plane start with the bit
realizing d if positive. The two diagonal entries are then a/2±d.
For w≠0, D_w≤A because a changed bit of mean p and correlation
r crosses in each orientation with probability p(1−p)(1−r).

Let U_H,U_L denote sums of squared diagonal entries of P,Q
respectively and U=U_H+U_L. Weight within-layer label costs by D_w.
The resulting sum is exactly the sum of the two squared matrix norms.
In particular

    H+L ≤ M(1−s)+U ≤ M,     U_H≥T²/4,     U_L≥c²/3.                (2)

The weighted heavy row sum Σ h_i R_i is at most M. The contribution
from Y is at least 1−b. Indeed on each upward label it is
Σ Y_ij²/(l_j F_w)≥F_w since destinations are distinct. The square
contributes at least 2−a+s. To see this, use the conditional expectation
from a square endpoint to the difference under X. Its squared
Hilbert–Schmidt norm is the square contribution, by symmetry. For
opposite nonzero labels the possible sources are disjoint. The odd
part therefore has exactly half the nonzero contribution, as seen
on normalized site indicators. On each centered affine function f
the odd part is (f(I)−f(J))/2. Summing its squared norm over an
orthonormal basis of the plane gives (2−a)/2. The zero label
contributes at least s by Cauchy. Thus s≤S.

Since b≤1, a≥.08. From (2), |u|<.96, so T>0 and s>0.
Also a+b≤√(3(M−1))<1.68, whence S<.60. The bound
a²/2+b²≥(a+b)²/3≥1.08²/3 gives d<.52 and 0<A<.38.

### Two row length estimates

For each block i=H,L let n_i=4,3 and T_i=T,c respectively.
Let J_i be the sum of √E_j/M over its sites. For any row, the
nonzero outgoing within-layer labels are distinct and include at
most one of each opposite pair. The sum of their D_w² is at most
A(1−s)/2. By Cauchy on the off-diagonal part of each row and the
triangle inequality on the resulting two-vectors, M J_i dominates
the norm with components

    U_i/s,    max(0,B_i−U_i)/√(A(1−s)/2),    B_H=H, B_L=L.

Use U_i≤Ms−U_other. The positive part of
(B_i+T_other²/n_other−Ms)/√(1−s) is nonincreasing in s, since
B_i+T_other²/n_other≤M by (2). We can therefore replace s by S
in both lower bounds, using T_i²/(n_i S) in the first.

Let P_H,P_L be affine lower bounds on H+c²/3−MS and L+T²/4−MS.
Use the tangents obtained by replacing each square x² by
2x₀x−x₀² at

    (a,b,u,c,d)=(.7465,.6906,−.2655,.4289,.0296).

A lower bound on the reciprocal square root in the second component is

    R = (2−A/(2·.1641)−(1−S)/(2·.6429))/.22968.

This is positive on our ranges. Use the tangent to the convex
function √(2/(xy)) at (.1641,.6429) and round the positive denominator
√(.1641·.6429/2) up. Even if P_i is negative, P_i R remains a lower
bound on the nonnegative second component. Taking a dot product with
(l,m) of norm at most one and using a square tangent gives

    J_i ≥ J'_i = [l(2q T_i−n_i q² S)+m P_i R]/M.                  (3)

### Circle loss and exact certificate

Let p_j be the diagonal entries of P,Q and e_j=E_j/(2M²).
The circle bound gives U+G≤Ms, with G=Σ p_j² e_j/(1−e_j).
Thus G≤M−H−L by (2). For a positive weight w set α=w/(1+w).
We have

    H+L−M+w(U+G/α−MS) ≤ 0.

Put g(x)=x²/(2α+(1−α)x²). By weighted Cauchy on each block,
its part of U+G/α is at least T_i² divided by
n_i−Σ g(√E_j/M). The tangent at t lies below g on [0,1] for the
constants below. The second derivative of g has sign 2α−3(1−α)x²,
positive at t, and the tangent is below g at one. Using (3) and
the square inequality for a ratio, the block contributes at least

    K_i = 2r T_i−r²[n_i(1−g(t)+t g′(t))−g′(t) J'_i].

| Block | t | r | l | m | q |
|---|---:|---:|---:|---:|---:|
| H | .4579 | .4847 | .4366 | .8996 | 1.0368 |
| L | .2842 | .1588 | .1048 | .9944 | .4003 |

Substitute b=S+3−M−a. The quadratic H+L−M+w(K_H+K_L−MS)
must be nonpositive. Use w=.67 on S in [0,.32] and .59 on
[.32,.60]. In each case the exact checker completes four squares
with positive pivots in a,u,c,d. The remaining polynomial is
concave in S and **exceeds .002 at both endpoints**. This proves
the contradiction. All strict certificate margins persist in a
neighborhood of M, proving the strict lower bound on M□.

## Witness and replay

Use the symmetric integer array W in [check.cpp](check.cpp).
Multiply each cell touching the triangle once by t in (0,1] and
normalize the whole array. The common upper bounds below are
rounded upward to trillionths at budget 1.99805597.

| Largest row | Largest label | Circle sum |
|---:|---:|---:|
| 1.998055969018 | 1.998055968678 | 1.998055969600 |

As in [#8261](https://github.com/isogeny-labs/crypto/pull/8261),
remove t from the triangle row sums and cross-layer label sums.
These factors cancel the square of each cell multiplier. The
remaining cost numerator uses the total weight at one and the
denominators use the nondecreasing stripped sums at zero. Every
used denominator stays positive. The strict margins are uniform
and persist for a slightly smaller budget.

Run `sh docs/square-limit/replay.sh` with GNU C++17, 64-bit long and
GMP C++ headers. The UBSan replay uses exact fractions. It checks
each reconstructed quadratic on all 243 points of a degree-two
interpolation grid. An independent vector-label calculation checks
the reduced witness and 25 positive lifts. Fourteen additional
examples test the copying calculation with three scales and a
label absent from the original square. Those examples check the
transfer of costs only. The general argument is above.
