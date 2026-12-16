# Five logarithmic values cannot carry rank three

In the complex ratio problem, suppose a finite maximizer beats
1/√2. On either axis, a rank-three quotient group must have
**at least six distinct point values modulo torsion**. More generally
no vector of additive logarithms of affine dimension three can take
only five values.

This is a computer-assisted exclusion. It uses local inequalities
on both a difference and a destination, strengthening the tests in
[#8248](https://github.com/isogeny-labs/crypto/pull/8248).
It covers arbitrary positive masses with no lower cutoff.
It does not resolve rank three for larger images or lower the
2^64 support cutoff of [#8247](https://github.com/isogeny-labs/crypto/pull/8247).

## The two local inequalities

For x≠y off 0,1 put r=y/x and t=(1−y)/(1−x). As in #8247, C is
the maximum operator norm of the matrix with entries c(x)c(y)
at (r,t), zero elsewhere, over finite nonnegative unit c. Finite
attainment is from [#8246](https://github.com/isogeny-labs/crypto/pull/8246).
Use inversion-symmetric nonnegative unit singular tests a,b. The
maximizer law π=c(x)c(y)a(r)b(t)/C has marginals μ=c², μ, α=a²,
β=b² by stationarity. Swap of x,y inverts the two labels.

Let v_i be the distinct point values of a vector of additive
homomorphisms applied to x/x₀, where x₀ is a fixed support point.
Write I,J for source and destination classes. Then W=v_J−v_I
depends only on R. Put m_i=P(I=i)>0, q_ij=P(I=i,J=j)=q_ji,
s_w=P(W=w). With w=v_j−v_i set

    z_ij = q_ij²/(m_i m_j s_w),     zero for absent differences.

These costs are symmetric and satisfy

    Σ_{i,j : v_j−v_i=w} z_ij ≤ 2,       Σ_i z_ij ≤ 2.          (1)

For the first inequality use Cauchy on each class rectangle to
bound q_ij²/(m_i m_j) by the sum of π²/(μ_x μ_y) there. Summing
at fixed w costs at most α(W=w)/C² since complementary pairs
(r,t) never repeat. For the second, Cauchy on X in class i and
R mapping to w bounds q_ij²/(m_i s_w) by the sum of π²/(μ_x α_r)
there. These conditions determine class j on active tuples.
At fixed j the complementary pairs (y,t) never repeat and cost
at most m_j/C². Divide through and use 1/C² ≤ 2. Interchange
the two labels for the other axis.

## An inequality for any number of values

For an oriented edge ij of difference w, including loops,

    q_ij = √(m_i m_j z_ij) Σ_{kl of difference w} √(m_k m_l z_kl).

This follows by summing the square roots in the definition of z.
Divide by m_i and sum over j. With d_i=√z_ii this gives

    1 = Σ_j m_j d_i d_j + Σ_{j≠i} m_j z_ij
        + Σ_{j≠i} Σ_{kl≠ij of same difference}
          √(m_j m_k m_l / m_i) √(z_ij z_kl).                   (2)

Here is a general dual test. Replace products d_i d_j and cross
terms √(z_ij z_kl) by nonnegative variables, identifying identical
products. For any positive u impose

    2√(A B) ≤ u A + B/u                                    (3)

on the corresponding variable, with A,B the two squared factors.
Keep (1) and require each right side of (2) to be at least one.
A nonnegative combination of these linear inequalities that gives
a contradiction excludes the mass vector. Coefficient upper bounds
on the right allow one combination to exclude a whole region.
This relaxation needs neither a positive minimum mass nor any
assumption that different edges have comparable flows.

## The two patterns

Five distinct values spanning affine dimension three have exactly
one independent affine relation. Equal nonzero directed differences
give either a midpoint or a parallelogram. All collisions must give
proportional relations. In the midpoint case there is just one
pair of consecutive edges up to reversal. In the parallelogram
there are two pairs of opposite sides. If there is no collision
the partition is already forbidden by #8248, inequality (2) there
with zero ambiguity and n=5.

Number vertices from zero. Write m as the following weights divided
by their sum L. Each parameter a,b,c,e ranges over [0,1]. Sort the
vertices involved in the relation by decreasing mass. In both cases
scale the last sorted row of (2) by c. This removes all divisions
by small masses. The other rows have scale one.

* Parallelogram, cases 0 through 2. The weights are
  (e, e a², e a² b, e a² b c², 1−e). Choose which of vertices
  1,2,3 is opposite 0. The other two perfect matchings give the
  two repeated pairs. Each cross product has coefficient vector

      (e a³ b c, e a b c, e a c, e a, 0) / L.

* Midpoint, cases 3 through 5. The weights are
  (e, e a², e a² c², (1−e)b, (1−e)(1−b)). Choose the middle
  vertex i among 0,1,2. Start with

      (e a² c, e c, e, 0, 0) / L.

  Multiply by 1, a or a c for i=0,1,2 respectively, and double
  coordinate i since the middle vertex has two incident edges.

These formulas follow by substitution in (2). Ratios of consecutive
sorted masses give the parameters or their squares, and e compares
the largest sorted mass to the total outside the relation. The
closed cubes also cover limits of positive masses. No claim is
made about a different problem obtained by deleting zero classes.

## Checking the boxes

Run `sh replay.sh` here with GNU C++17. It runs six independent
cases with signed integer overflow checks. The search bisects one
coordinate at a time and must certify both children. Reaching the
depth guard is a failure. Box counts may depend on pivot choices.

Normalized masses achieve their maxima at corners since they are
separately linear-fractional in the parameters or their squares.
For the scaled row, if the lower endpoint of c is positive, multiply
both its left side and ordinary terms by that endpoint and retain
the cross coefficient upper bound. This weakens the inequality
after division by the new scale. At lower endpoint zero use zero
on the left and the upper scale on ordinary terms.

For midpoint cross coefficients, take numerator parameters at
upper endpoints and minimize the denominator with e fixed at its
upper endpoint, using monotonicity of e/(1+e K). For the square
the first coefficient is increasing in all parameters. In the
remaining three, maximize e, take b,c high when present in the
numerator and low otherwise. Monotonicity in c when present follows
from 1+e a²(1+b) ≥ e a² b c². The remaining factor a/(1+k a²)
is bounded using a² ≥ 2a₀a−a₀² for lower endpoint a₀ and taking
the larger endpoint ratio with this linearized denominator.

The implementation uses column zero for a common target replacing
one in (2). The simplex routine only suggests multipliers. It may
perturb a search copy to break ties. LP::certify independently
checks a nonnegative combination against the original inequalities
in the form Ax ≤ b. It rounds multipliers to nonnegative integers,
rounds left coefficients down and right sides up at scale 10^9,
and accumulates in signed 128-bit integers. Each auxiliary variable
is in [0,2] by (1) and its product definition. Thus any negative
auxiliary coefficient can be moved to the right at twice its
absolute value. Acceptance requires the remaining target coefficient
to exceed that enlarged right side. A target of one is impossible.

For clarity on rounding, endpoints are exact dyadics through depth
49. On IEEE binary64 with round-to-nearest and contraction disabled,
the two-unit outward padding after nearest-integer rounding exceeds
the coefficient errors. All box expressions use nonnegative sums,
products, maxima and quotients with denominators at least one
(apart from the exact zero divided by the high scale). Subtractions
of endpoints are exact dyadics. Expanding even the midpoint
coefficient calculation uses fewer than 200 elementary operations
counting repeated factors, so relative error is below 10^−12
by multiplying the per-operation factors (1±2^−53) or their
reciprocals. Positive terms stay normal at this depth. In (3) take
the actual binary64 u as exact, with only its reciprocal rounded.
All coefficients have magnitude below 100. Even after scaling,
the error is below 0.11 units. Zero entries are exact structural
zeros. The checker needs no correctness assumption about simplex
optimality, the split heuristic or the accuracy of pow in choosing u.
