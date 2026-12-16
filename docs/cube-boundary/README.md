# Only affine squares can survive on the punctured-cube boundary

Consider the local and circle tests of
[#8263](https://github.com/isogeny-labs/crypto/pull/8263).
Along a sequence with limiting budget strictly below two, suppose
the site masses converge and at least one tends to zero. Then

* Exactly four masses have positive limits. Their vertices form an
  intact coordinate square or a diagonal rectangle (an affine square).
* The other three masses are pairwise comparable. In particular
  even a single intermediate scale is impossible.
* The infimum over **all** boundary limits is an attained minimum
  in two explicit reduced problems, with
  **1.92 < M_boundary < 1.99805597**. The lower bound now applies
  to every degeneration. Attainment refers to reduced tables.

Up to permuting the three bits, the possible heavy sets left are
{0,1,2,3} and {1,2,5,6}. The first occurs by #8263. Whether the
second occurs below two remains open. We do not determine the
numerical optimum or exclude a better interior law.

## Setup and the small-support obstruction

Use the three bits of i=0,...,6 as real vectors v_i. For a symmetric
probability table q with positive row sums m_i let s_w be the total
mass of directed difference w=v_j−v_i. Write

    z_ij = q_ij²/(m_i m_j s_w),    R_i = Σ_j z_ij,    E_i = Σ_j z_ij².

A zero cell costs zero even at a missing label. Require at M>0

    R_i ≤ M,    Σ_{ij of difference w} z_ij ≤ M,
    Σ_i z_ii/(1−E_i/(2M²)) ≤ M.                                  (1)

Use the small-support result of
[#8256](https://github.com/isogeny-labs/crypto/pull/8256)
and its four- and five-site predecessors. No four to six distinct
sites of affine dimension three with positive marginals pass (1)
at M<2. Their circle test relaxed to two follows from ours.

We can therefore discard sites if we preserve limiting costs on
retained cells and still span dimension three. More precisely,
pass to a subsequence with convergent costs. If a smaller symmetric
table with positive marginals has limiting costs at most those
of the original on the retained sites, it passes eventually at
any fixed budget strictly between the limit and two. This follows
by monotonicity, continuity and E_i≤M² on the original tables.

## Removing the smallest scale

Pass to subsequences throughout. Write ε=min m_i. Let B be the
sites with m_i/ε tending to infinity, H the sites with positive
limiting mass. We have ∅≠H⊆B. All other masses are comparable to ε.
Take limits of q_ij/ε in the extended half-line. For a separate
finite description of arbitrary rates by integer powers see
[initial.md](initial.md). Here only the last scale is needed.

Keep first just cells with q_ij/ε tending to infinity, then
normalize. Both endpoints lie in B. Every row of B and every
retained label loses only O(ε), a vanishing relative loss. Total
mass tends to one. Thus B has affine dimension at most two.

Let L be all sites outside the affine hull of B. For i in L,
consider cells in its row with positive limiting q_ij/ε. There
are only two types.

* If j lies in B, the difference is outside the direction space
  of B, so its mass is O(ε). Bounded cost forces j in H.
* Otherwise m_j is comparable to ε, so bounded cost forces a
  positive limiting label mass. This requires a difference of
  two sites of H. Thus j also lies in L.

Join distinct i,j in L if for some a,b in H

    v_i−v_a = ±(v_j−v_b).

This includes all pairs in the second case and all light sites
sharing a cross label in either orientation. For any union K of
components retain the large cells on B as above, and the cells of
positive limiting q_ij/ε incident to K, symmetrically. Normalize.
Each retained light row loses o(ε). Labels of the second type
retain their positive limits. For a cross label every cell of
order ε on that label has one endpoint outside the affine hull
of B, and the other in H. Indeed two endpoints of mass O(ε)
would require a positive limiting label mass, impossible here.
Hence its entire leading mass is retained by closure of K.
All retained costs have their original limits.

Taking K=L gives dimension three, so B and L exhaust the sites.
No proper union K may have B∪K of dimension three. Moreover, in
the construction with K=L we may replace the large cells by just
those with positive limiting mass. These preserve H and all
positive limiting labels, and do not affect cross labels. Thus
if H∪L spans dimension three we must have H=B.

### Finite census

Enumerate nonempty proper B of dimension at most two and nonempty
H⊆B. Apply the preceding three deletion tests. With mask Σ 2^i
over sites i the only remaining pairs have H=B and mask

    15 22 25 37 42 51 60 67 76 85 90 102 112.

The checker also repeats the census joining all sites with equal
or opposite images modulo the direction space of H, taking the
origin in H. This coarser grouping gives the same list. Seven
sets are triangles. The other six are the two square types above.

## The two-scale problem and recovery

For any surviving candidate write X for the heavy block limit,
Y for the heavy-to-light block divided by total light mass and
Z for the light block divided by total light mass, taking limits.
X and Z are symmetric, X has total one and Y,Z together have
total one. Require nonnegative entries and positive vectors

    h = row sums of X,    l = column sums of Y + row sums of Z.

Let D_w sum X over directed label w. For each cross label let F_w
sum Y over **both signs** of w, counting each heavy-to-light
entry once. This equals the leading directed mass after including
the transpose. No cross label occurs within H. Require Z_ij=0 if
its D_w is zero. Use (1) with costs

    X_ij²/(h_i h_j D_w),    Y_ij²/(h_i l_j F_w),    Z_ij²/(l_i l_j D_w)

and transpose the middle costs. Bounded costs force the support
condition on Z. Every positive reduced entry has its stated cost
by cancellation, and setting other costs to zero can only help.

Conversely normalize the symmetric array with blocks X,tY,tYᵀ,tZ.
Each used denominator has the required leading term. The costs
converge to those displayed, so every strictly larger budget works
for sufficiently small positive t. This proves both directions,
including disappearing labels.

## Excluding all seven triangles

Work at the relaxed budget two. Write s=D_0 and define

    P_ij=X_ij/√(h_i h_j),    Q_ij=Z_ij/√(l_i l_j),
    tr P=1+a,    tr Q=c,    b=√lᵀ Q √l.

Weight within-layer label inequalities by D_w. This bounds the
sum of squared matrix norms by two. In orthonormal bases starting
with √h and √l the first diagonal entries are 1 and b. By Cauchy,

    a²/2 + b² + (c−b)²/3 ≤ 1.                                    (2)

Write p_i=P_ii. The nonzero directed differences on a triangle
are unique, so the heavy off-diagonal costs are X_ij/(h_i h_j).
Their h-weighted row sum is Σ(1−p_i)=2−a. Loops contribute at
least s by Cauchy. Cross costs contribute at least 1−b. Indeed
on each sign pair they contribute Σ Y_ij²/(l_j F_w) ≥ F_w
because the light endpoints are distinct. Repetition would give
a midpoint of two distinct binary vertices. Thus

    s ≤ a+b−1 ≤ √3−1 < 3/4.

In particular a≥0 and s>0 by tr P≥1. Write E_i for full row
energies. The three heavy rows satisfy

    Σ_H E_i ≥ (2−a)² + (1+a)^4/(27·(3/4)²).

For the first term use Σ_{i<j in H}(h_i+h_j)z_ij=2−a and
Σ_{i<j in H}(h_i+h_j)²=1+Σ h_i²≤2. Both orientations count.
For the second use Σ p_i^4/s² and convexity.

Multiply the circle inequality by s. Light terms contribute at
least c²/4. For heavy sites use p_i²/d ≥ 2r p_i−r²d with
d=1−E_i/8. Tangent-bound the fourth power at t=7/4. With
r=13/20 this gives

    2r(1+a)−3r² + r²[(2−a)²+t³(4(1+a)−3t)/(27·(3/4)²)]/8
      + c²/4 − 2(a+b−1) ≤ 0.

Adding the left side of (2) minus one gives a quadratic with
minimum **above .028**, a contradiction. The replay verifies
the completed squares by exact interpolation.

## Boundary budget and compactness

For both remaining types apply the lower-bound argument of
[#8263](https://github.com/isogeny-labs/crypto/pull/8263)
from “Lower bound from separate traces” onward. Here are the
geometry checks needed for that transfer.

* The heavy layer is an affine copy of the two-bit square, preserving
  all difference equalities and the two standardized bit functions.
* The cross contribution to the heavy weighted sum is at least
  1−b by the sign-pair argument above, also for the diagonal type.
* Q has size three. Every used off-diagonal light difference has
  positive D_w, so its mass is bounded by the same bit crossing
  estimate. Outgoing labels at any site contain at most one of each
  opposite pair, since binary vertices have no proper midpoint.

Thus the same norm bounds, row length bounds and circle certificate
apply unchanged. They exclude 1.92. On the diagonal type the
only allowed off-diagonal light pair for H={1,2,5,6} is {0,4}.
The coordinate example of #8263 supplies the strict upper bound.

For either type, reduced feasible tables at a fixed budget below
two form a compact set. Indeed take a convergent subsequence in
the closed simplices. Lift its nth member with t small enough that
total light mass is below 1/n and budget increases by at most 1/n.
A lost heavy site would contradict the four-site conclusion. A
lost normalized light mass would contradict comparability, since
the lifts have exactly the prescribed light ratios. Thus all row
masses stay positive in the reduced limit. Bounded costs preserve
the support condition, and zeroing vanished entries preserves
the inequalities by lower semicontinuity. This also works with
converging budgets below two. Hence the smaller infimum is attained
and strictly exceeds 1.92. In particular the coordinate minimum
itself is attained in the reduced problem, settling that question
from #8263.

## Verification

Run `sh docs/cube-boundary/replay.sh` with GNU C++17 and GMP.
The UBSan replay checks the two censuses, square geometry and
triangle polynomial against [check.txt](check.txt). The small-site
obstruction and the square certificate are cited results. These
claims concern the abstract probability tests only.
