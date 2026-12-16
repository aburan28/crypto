# A rank-three axis needs at least seven values

**No six-value logarithmic image of affine dimension three passes
the strict local and circle tests.** The computer-assisted proof
covers all 14 patterns from [#8250](https://github.com/isogeny-labs/crypto/pull/8250)
with one verifier. It includes the octahedron and gives an independent
route through the prism, without using the prism range splits.

Consequently a finite complex ratio maximizer above 1/√2 with
either quotient group of rank three has **at least seven distinct
values modulo torsion on that axis**. For smaller images we use
the four-value obstruction of [#8248](https://github.com/isogeny-labs/crypto/pull/8248)
and the five-value result of [#8249](https://github.com/isogeny-labs/crypto/pull/8249).
This does not exclude larger rank-three images, lower the global
support cutoff, or establish sharpness of 1/√2.

## Hypotheses and reduction to fourteen patterns

Let v_x be six distinct real vectors spanning affine dimension
three. A symmetric probability table q has positive marginals m_x.
Write s_w for the mass of directed difference w=v_y−v_x. Use

    z_xy = q_xy²/(m_x m_y s_w),   d_x = √z_xx,
    R_x = Σ_y z_xy,                E_x = Σ_y z_xy²,

with cost zero for absent labels. We assume the local bounds with
some M<2 and the circle inequality relaxed to budget two,

    R_x ≤ M,    Σ_{xy of difference w} z_xy ≤ M,
    Σ_x d_x²/(1−E_x/8) ≤ 2.                                      (1)

These are necessary on the free quotient in the complex ratio
problem by [#8251](https://github.com/isogeny-labs/crypto/pull/8251)
and [#8252](https://github.com/isogeny-labs/crypto/pull/8252).
There M=1/C². The geometry behind the last inequality requires
constant modulus within a class on the chosen axis.

By the active-collision argument of #8250, relations from repeated
differences span the entire two-dimensional affine relation space.
Briefly, centered functions annihilating all active collisions
have increments determined by the difference. For an orthonormal
basis of size D the sum of endpoint correlations is at most
√(D(M−1)). The odd conditional projections on the difference
therefore cost at least (D−√(D(M−1)))/2, at most M−1 by (1).
Thus D≤4(M−1)<4. Affine functions already supply three.
Strictness is needed at this step. The subsequent checks use M=2.

The code enumerates pairs among all 105 midpoint and parallelogram
relations up to sign. It rejects planes identifying two points,
recovers every such relation in each plane by Gram determinants
and canonicalizes under all permutations. It realizes the 14
representatives by solving for two pivot coordinates and checks
the resulting directed differences independently. Orbit numbers
match #8250. Only difference equalities enter the proof.

## Parity and mass coordinates

For every collision v_y−v_x=v_l−v_k between distinct directed
edges of nonzero difference, count the four indices x,y,k,l with
multiplicities. Call a subset even if every collision uses it
an even number of times. Even subsets form a binary vector space
of dimension at least four. Indeed the integer relation matrix
has rank two over the rationals, so its rank modulo two is at
most two. The full set is even.

We use a partition into four or three nonempty even blocks.
Such a partition into at least three always exists here. Choose
three even indicators independent modulo the constant and map
each point to its three membership bits. The image affinely
spans the binary three-space, but misses at least two points.
These two points form a line. Project along its direction onto
the binary plane. One point of that plane is missed, and the
other three must occur by affine spanning. The three fibers
are even since each is the support on the image of a binary
affine function taking one there and zero at the other two.

The verifier searches partitions directly, preferring four
blocks. In each block choose an anchor of maximum mass. Write
p_g for the mass of anchor g divided by the sum of anchor masses.
If there are three blocks, choose a nonempty even subset avoiding
all anchors. This is possible by dimension. Mark its members
with b_x=1, and let t be the maximum, among marked points, of
mass divided by the mass of the corresponding anchor. Choose a
leader attaining t. For four blocks mark nothing and use t=1.

With g(x) the block of x put

    n_x = p_{g(x)} t^{b_x} w_x²,     S = Σ_x n_x,     m_x=n_x/S.

Here w=1 on anchors and the leader. The other two w coordinates
independently range over [0,1]. These parameters cover every
positive mass vector by construction. The p simplex has dimension
two or three, and only the three-block case needs variable t.
We may include zero faces once denominators have been removed.

The verifier enumerates all choices of anchors and leader. For
fixed anchors just one valid marked subset suffices. It identifies
choices related by permutations preserving all difference
equalities and the block partition, allowing block permutations.
This uses no symmetry of q. The 14 patterns require 60 choices
after this reduction. For the octahedron (orbit 14) there is only
one. Its three blocks are antipodal pairs. In the notation of
[initial.md](initial.md), t is the largest squared ratio and the
other two ratios are divided by √t.

## Polynomial stationarity equations

For each x let the sum below range over y≠x and all other edges
(k,l) of the same directed difference as (x,y). Of the four block
occurrences cancel g(x) and one matching occurrence. The remaining
two have a common label j by parity. Then

    w_x S = w_x Σ_y n_y d_x d_y + w_x Σ_{y≠x} n_y z_xy
            + Σ_{y,k,l} p_j t^a w_y w_k w_l √(z_xy z_kl),         (2)
    a = (b_y+b_k+b_l−b_x)/2.

Indeed √s_w is the sum of √(m_x m_y z_xy) over that difference.
Multiply by the summand for xy, sum over destinations and divide
by m_x. Multiplying by S w_x gives (2). The stay terms use
the zero difference. For a mixed term the square roots of the
block masses cancel as stated. Mark parity gives a=0 or 1.
Thus no singular mass ratios remain. This includes midpoint
relations, where one index occurs twice.

In the octahedron, the differences between two antipodal pairs
give two mixed products. If H,L denote their heavier and lighter
points, these are the geometric means for HH with LL and for
HL with LH. The within-pair differences are unique. The code
generates these products from directed differences just as for
all the other patterns.

## Proof over the continuous parameters

We use the common-multiplier method of
[#8255](https://github.com/isogeny-labs/crypto/pull/8255).
A region consists of a simplex in p and intervals in the two free
w coordinates and, when needed, t. Equations (2) are separately
affine in p and t, and their right sides have nonnegative monomial
coefficients in the free w variables.

Interpolate using independent endpoint draws of the w coordinates
with their prescribed means. This increases the right sides by
separate convexity. With W_x the upper endpoint and Δ_x the width
(zero for fixed coordinates), set

    e_x=p_{g(x)} t^{b_x} Δ_x²/4,       G=Σ_x e_x.

The increase of the left side in expectation is at most
W_x(G+2e_x). For terms indexed by y≠x use independence and the
variance bound Δ_y²/4. For the cubic term use
E[U³]−w³=E[(U−w)²(U+2w)]≤3W Var(U) for a draw of mean w.
Subtract this allowance at every corner. The correction remains
separately affine in p,t. Thus each true left-minus-right
residual dominates the interpolation of its corrected corner
residuals.

For each region the search finds a common nonnegative combination
of the six residuals that is strictly positive at all corners,
contradicting (2). There are 16 or 24 corners. Auxiliary
inequality prices may vary by corner. A failed search subdivides
one interval or bisects a simplex edge. Both children must pass.
The finite cover includes the limits of vanishing positive masses.
Reaching the depth guard fails the proof.

## Reproducible certificates

Run `sh replay.sh` here with GNU C++17. The script starts a
separate process per representative and compares the certified
chart counts to [check.txt](check.txt). No external solver is
required.

The static relaxation uses 21 stay products d_x d_y, 15 undirected
off-diagonal z and at most six mixed products. Each lies in [0,2].
It imposes the local bounds, and for each geometric mean uses
2√(AB)≤aA+B/a with positive test parameters a. It also uses the
following cuts from [#8254](https://github.com/isogeny-labs/crypto/pull/8254)
on prefixes J, or all subsets for the prism.

    Σ_x d_x² + Σ_{x in J} [0.09 d_x²−0.085(2−R_x)] ≤ 2.

Indeed E_x≥R_x²/6. The tangent of 1/(1−R²/48) at 2 is at least
1.09−0.1(2−R) on [0,2]. Multiply by d_x² when it is at most
0.85. Otherwise E_x≥d_x⁴>0.85² already gives a reciprocal above
1.09. Apply (1) and use the trivial reciprocal bound one outside J.

The search reuses a simplex basis, but acceptance is checked
against the original constraints. For each corner let c₀+c·X be
the negative combined residual. For static inequalities AX≤b the
integer check verifies with nonnegative prices y that

    −c₀ > y·b + 2 Σ_j max(0,c_j−(yᵀA)_j).

This suffices by the auxiliary bounds. Both search paths verify
each corner with the same six multipliers. Search perturbations
and heuristic cuts never enter the acceptance test.

As in #8255, take the finite clamped binary64 multipliers and
positive test parameters as exact. Prices are rounded to integer
multiples of 10^−9. Coefficients c,b are rounded up and A down
with two units of padding after nearest rounding. Accumulation
uses signed 128-bit integers. The dyadic endpoints are exact
through depth 40. On IEEE binary64 with nearest rounding and
contraction disabled, each weighted coefficient sums six terms
with weights at most one. Each row coefficient uses fewer than
100 elementary operations with factors at most one except for
small integer constants, and absolute intermediate values below
20. Even allowing 600 rounding errors of 20·2^−53 and a factor
of ten for propagation gives less than 0.02 scaled units. Static
coefficients use small constants and a reciprocal with 0.01<a<100.
Skipped zeros in the static matrix are structural.

The independent numerical checks generate 16 symmetric tables
per chart, obtain labels directly from coordinates, and test (2)
and the interpolation direction. Those 960 samples are separate
from the proof. The conclusion for seven or more values remains
open.
