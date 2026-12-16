# Four points satisfy the sharp ratio-matrix bound

For any four or fewer distinct complex points off 0,1 and
any complex amplitudes c_i, the matrix below satisfies

    ‖D‖op ≤ (Σ |c_i|²)/√2.                                      (1)

Equal amplitudes on two opposite points attain equality.
This advances the three-point result of
[#8242](https://github.com/isogeny-labs/crypto/pull/8242).
By its characteristic-zero reduction, a larger asymptotic
Jacobi constant would now require a finite complex witness
with at least five points. The universal conjecture remains
open.

The proof uses two facts. An empty corner controls special
pairs even when they share endpoints. In the presence of a
collision and a special pair, the other ratio cells cannot
all belong to one connected component. Section 5 gives a
criterion for arbitrary support sizes.

## 1. Orbit cells

For each ordered pair of distinct points x,y put
c_x conjugate(c_y) at row y/x and column (1−y)/(1−x)
of D, with zeros elsewhere. The ratios determine x,y.
Taking entrywise absolute values can only increase the
operator norm by the triangle inequality. Assume therefore
that c_x≥0 and Σ c_x²=1, excluding the trivial zero case.
Write μ_x=c_x² and d=Σ μ_x².

Group rows and columns into inversion orbits [r]={r,1/r}.
The nonnegative matrix is invariant under simultaneous
inversion. A nonnegative maximizing singular pair exists
by taking absolute values. Adding its inverted pair and
normalizing gives an invariant maximizing pair, since the
two sums still satisfy the singular equations. Thus we may
work in the orthonormal basis of normalized orbit indicators.

Each unordered pair xy contributes to one cell of the
compressed matrix, with value

    √(μ_x μ_y)         in an ordinary cell,
    √(2 μ_x μ_y)       if x+y=0 or x+y=2.

Indeed the two directed entries are summed and divided by
the square root of the product of the orbit sizes. Call
the latter pairs special. They lie in row [−1] or column
[−1], whose intersection is empty. No special cell can
have another pair: one orbit is a singleton and the two
possible directed slots are already used. An ordinary cell
has four slots, hence at most two pairs. Two pairs in it
constitute a collision.

Treat occupied cells as edges between row and column
vertices. Disjoint connected components give separate
matrix blocks, so only the largest block norm matters.

## 2. The empty corner

First assume no collision. Put A=Σ μ_x μ_y over pairs
summing to zero and B the corresponding sum for two.
Each family is a matching. The compressed matrix, with
the special row and column first, is bounded in operator
norm by the scalar matrix

    [    0      √(2A) ]
    [  √(2B)     √S   ],     S=(1−d)/2−A−B.

Indeed take the two block norms of each test vector and
bound the ordinary block by its Hilbert–Schmidt norm.
Since A,B≤1/4 by the matching property and total mass,
the scalar matrix has squared norm ≤1/2 exactly when

    S ≤ 1/2−2A−2B+8AB.

This follows from the two-by-two positive semidefinite test
on half the identity minus the matrix times its transpose,
using the determinant and the first diagonal entry. If
2A=1/2 the displayed condition forces S=0, which also
settles the degenerate case.

It suffices that A+B−8AB≤d/2. We have A,B≤d/2 by
2μ_x μ_y≤μ_x²+μ_y² within each matching. If A≥1/8
then A+B−8AB≤A, and likewise for B. If both are below
1/8 the expression is increasing in each and at most 1/8.
Thus **every collision-free support with d≥1/4** satisfies
(1), covering all collision-free four-point cases.

## 3. Geometry of a collision

Orient the two pairs as xy and zw so that

    y/x=w/z=r,     (1−y)/(1−x)=(1−z)/(1−w)=t.

The second ratios must invert since identical directed
coordinates determine the same pair. Neither r nor t is
±1. Solving gives

    s=x+y−1,     z=x/s,     w=y/s,
    1−z=−(1−y)/s,           1−w=−(1−x)/s.

Here s≠0 by the equations, s≠1 since the pairs differ,
and s≠−1 since r≠−1. All four points are distinct. For
example if z=y, substituting x=sy gives (1−y)(x+y)=0,
impossible. The same reasoning excludes w=x, and s≠1
excludes the other shared endpoints.

The six pairs split into three perfect matchings. The
following table gives representatives up to inversion.

| Group | Pair | Row | Column |
|---|---|---|---|
| P | xy, zw | r | t |
| Q | xz | 1/s | −t/s |
| Q | yw | 1/s | −1/(st) |
| R | xw | r/s | −1/s |
| R | yz | 1/(rs) | −1/s |

Within Q the columns are distinct up to inversion because
t² and s² differ from one. Likewise the rows in R are
distinct. Pairs from different matchings share an endpoint,
so cannot collide. Thus four points admit at most one
collision.

With no special pairs the squared Hilbert–Schmidt norm
after compression is

    (1−d)/2 + 2√(μ_x μ_y μ_z μ_w) ≤ 1/2

by arithmetic-geometric mean on the four squared masses.

## 4. A collision together with a special pair

Replacing each point by its complement transposes D. We
may therefore assume there is a pair in row [−1]. It must
belong to R, and interchanging x,y and z,w simultaneously
if needed puts it at xw. Consequently r=−s. Solving for
x gives

    x=(s+1)/(1−s),      t=−(s+s⁻¹)/2.

Call two groups linked if some of their cells share a row
or column. Direct comparison in the table gives the
following necessary conditions. Each comparison allows
equality or reciprocal equality.

| Groups | Shared row requires | Shared column requires |
|---|---|---|
| P,Q | impossible | t²=−s or −1/s |
| P,R | s³=1 | impossible |
| Q,R | s³=−1 | t=s² or 1/s² |

For example the R rows are −1 and −1/s². A shared column
between P and R would require t=−s or −1/s, forcing s²=1.
The Q columns compared with −1/s give t=1 or t=s^(±2),
and t=1 is excluded.

If |s|=1 then |t|<1 since s≠±1. Thus no column condition
holds, and at most one row condition holds. If |s|≠1
neither row condition holds. Two column conditions together
would give |s|^(±1)=|s|^(±4), impossible. Therefore **at
most one pair of groups is linked**.

There is only one special row pair. A special column pair
requires t=s or 1/s in Q. This forces |s|≠1 and excludes
both column conditions by taking moduli. Thus when there
is a second special pair, all groups are separate.

Every block now contains at most one special pair. If it
contains P, it omits another whole matching. The sum of
μ_i μ_j over that missing matching is at least
2√(μ_x μ_y μ_z μ_w), exactly enough to cover the collision
term in §3. Thus in all blocks the squared Hilbert–Schmidt
norm is bounded by

    (1−d)/2 + μ_i μ_j ≤ 1/2,

where the last product refers to the possible special pair
and is taken as zero if absent. This completes (1).

## 5. A component criterion for larger supports

For any one connected block normalize the masses of the
points appearing in it to sum to one. Any bound for that
block scales back by its original total point mass, at
most one. Define A,B,d for this block as in §2, counting
only special pairs in it. Let F be the sum of μ_i μ_j over
all unordered pairs of these points missing from the block.
Let G be the sum of 2√(μ_i μ_j μ_k μ_l) over collisions
in the block. The ordinary block's squared Hilbert–Schmidt
norm is now (1−d)/2−A−B−F+G. Section 2 proves (1) if
each block satisfies

    G−F + A+B−8AB ≤ d/2.                                      (2)

Here is an amplitude-independent sufficient condition.
For each collision select one of the two other perfect
matchings on its four points, with both selected pairs
missing from the block. Require that no missing pair is
selected twice within the block. Then G≤F by the same
arithmetic-geometric mean argument as in §4. If in addition
the special pairs in that block form a matching, we have
A+B≤d/2. Alternatively it suffices that the block involves
at most four points, giving d≥1/4. The choices and conditions
can be checked separately in each block.

In particular any counterexample requires a block on at
least five points where the selection fails or the special
pairs share a point. For a collision-free counterexample
that block must also have d<1/4 and A,B<1/8. Failure of
(2) alone does not certify a counterexample because the
ordinary block norm can be smaller than the estimate used.

## Native replay

Run `sh replay.sh` with C++17 and UBSan. The [checker](check.cpp)
independently forms ratio orbits on every four-subset off
0,1 over three prime fields. It checks collision uniqueness
and the link restrictions for the mixed cases. For supports
with a collision or at least two special pairs, it also
constructs the uncompressed directed matrix and tests all
16 choices of amplitudes in {1,2}. For m the squared norm
of the amplitudes it finds a positive integer vector v with
2 DD* v ≤ m² v componentwise. Scaling by v bounds the maximum
row sum, certifying (1) on each tested input.

The [output](check.txt) covers 1,479,121 supports, 150 mixed
cases and 245,856 certificates. The finite-field checks are
independent examples. The proof over the complex numbers
uses the ordinary absolute value and does not rely on
extrapolation from those fields.
