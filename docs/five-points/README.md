# The sharp ratio bound on five complex points

For at most five distinct complex points off 0,1, put
c_x conjugate(c_y) at row y/x and column (1−y)/(1−x)
for each ordered pair x≠y, zero elsewhere. The ratios
determine the pair. For all complex amplitudes,

    ‖D‖op ≤ (Σ |c_x|²)/√2.

The constant is attained on two opposite points of equal
amplitude magnitude. This extends [#8243](https://github.com/isogeny-labs/crypto/pull/8243)
by one point. The collision-free argument is analytic.
The proof with collisions includes an exact polynomial
enumeration in [patterns.cpp](patterns.cpp). The independent
finite-field examples in [check.cpp](check.cpp) have no role
in proving the complex theorem.

By [#8242](https://github.com/isogeny-labs/crypto/pull/8242),
a larger asymptotic Jacobi constant now requires a complex
witness on at least six points. Arbitrarily large supports
remain open.

## 1. A larger empty corner

Take absolute values and normalize Σ c_x²=1, as in #8243.
Group row and column ratios into inversion orbits. A
nonnegative top singular pair can be made invariant by
adding its simultaneous inverse, so normalized orbit
indicators preserve the norm. Write μ_x=c_x². Each unordered
pair contributes √(μ_x μ_y), with an extra factor √2 if
x+y=0 or 2. Such special pairs occupy the special row or
column [−1], respectively. Their intersection is empty.
A cell contains at most two pairs, since there are at most
four directed slots. A double cell is called a collision.
Special cells have only two directed slots and cannot collide.

Consider one connected component of the bipartite graph of
occupied cells. They are separate matrix blocks. If fewer
than five points occur use #8243 on those points, since
discarding entries cannot increase the nonnegative matrix
norm. Otherwise write

* d=Σ μ_x²,
* A,B for sums of μ_x μ_y over this block's special row
  and special column pairs respectively,
* F for the sum of μ_x μ_y over pairs missing from the block,
* G for the sum of 2√(μ_x μ_y μ_z μ_w) over its collisions
  xy,zw.

The block's squared Hilbert–Schmidt norm is
T=(1−d)/2 + A+B+G−F. Each special family is a matching,
so A,B≤min(d/2,1/4).

Suppose an empty submatrix separates row and column groups,
giving a block form [0 U / V W]. Write a,b for the squared
Hilbert–Schmidt norms of U,V. Replacing each block by its
Hilbert–Schmidt norm bounds the operator norm by Cauchy.
For this scalar two-by-two matrix the sufficient test is

    a<1/2,      T ≤ 1/2 + 2ab.                                  (1)

Indeed the determinant of half the identity minus its row
Gram is 1/4−T/2+ab. At a=1/2 this test also works if b≤1/2,
since W must then vanish.

With just the special corner use a=2A,b=2B. It suffices that

    A+B−8AB ≤ d/2 + F−G.                                      (2)

If G≤F and either A or B is at least 1/8, the left side
is at most max(A,B)≤d/2. Otherwise for A,B≤1/8 the left
side is ≤1/8 by monotonicity. A missing pair ij still
available after accounting for G gives d/2+μ_i μ_j≥1/8
by merging those masses and using Cauchy on four masses.
More generally, a partition into four groups with all
within-group pairs available gives the same bound on any
number of points.

## 2. Collision-free blocks

By §1 only full ten-pair blocks with d<1/4 and A,B<1/8
need attention. Suppose at least two ordinary pairs lie
outside the columns occupied by the special row. Let J be
the sum of their mass products. Each product is at least
1/8−d/2 by merging, so J≥1/4−d. Enlarge the empty corner
to the special row against **all** columns it misses,
including the special column. Now a=2A,b≥2B+J. Condition
(1) follows from

    A+B−8AB−4AJ ≤ B + 4A(d−2B) ≤ d/2,

using 0≤B≤d/2 and 4A≤1/2. One may transpose this test.

It remains to show one orientation has two such ordinary
pairs. If both fail, let r,c be the counts of special row
and special column pairs, each at most two. Of the 10−r−c
ordinary pairs, at least 8−r−c occur in the intersection of
the r neighboring columns and c neighboring rows.
Thus 8−r−c≤rc, forcing r=c=2. In particular two ordinary
rows cover at least seven of the eight pairs outside the
special row, and likewise for columns.

Two opposite pairs give points ±x,±y and a fifth z. The
four pairs across the opposite pairs use rows [y/x] and
[−y/x], twice each. If the rows differ, both must be among
the two covering rows. These are closed under negation, so
the pairs from z to each opposite pair are covered together
or neither. Hence all eight pairs are covered. If the rows
coincide, y/x=±i. The four ratios from z to ±x,±y are
distinct before inversion and none belongs to [i], since
that would repeat a point. One further row covers at most
two of them. This case cannot cover seven.

The same argument on the complements covers all eight
nonspecial-column pairs by two columns. Ten distinct cells
would therefore fit into a three-by-three grid, impossible.
This completes the collision-free case.

## 3. What the algebraic enumeration must prove

For a collision xy,zw one can orient the pairs with equal
row ratios and inverse column ratios. The coordinates take
the form proved in #8243 §3,

    s=x+y−1,    z=x/s,    w=y/s,    t=(1−y)/(1−x).

Here s≠0,±1. All four points differ, and no other collision
on the same four points is possible. The two other perfect
matchings are {xz,yw} and {xw,yz}. If one is entirely
missing from the block, its two mass products cover the
collision term by arithmetic-geometric mean.

The following are the exact tests in the function verify.

1. For one collision and no specials, G≤d/2 by arithmetic-
   geometric mean on the four squared masses. No enumeration
   is needed.
2. For one collision with specials, one of its alternative
   matchings is missing. If there are at least two specials,
   at least three pairs in total are missing.
3. For multiple collisions there are exactly two, no specials,
   and an alternative matching of the designated collision
   is missing.

These properties suffice. In case 2 the matching covers G.
One special costs at most d/2. For more specials use the
remaining missing pair in (2). In case 3 the matching covers
one collision and the other costs at most d/2. In each case
the squared norm is at most 1/2.

## 4. Why the 108 parameterizations cover all cases

Only the block containing the designated collision is tested.
The arguments below allow repetitions of configurations
between parameterizations.

### A special pair inside the four points

Transpose by taking complements if necessary. By #8243 §4
we may arrange w=−x, so

    x=(s+1)/(1−s),    y=−sx,    z=x/s,    w=y/s.

For the fifth point to occur in this component, a pair
involving it must share a row or column with an old pair.
A row link makes the fifth point u v / w' for old points
u,v,w' with v≠w', allowing both orientations. A column link
has the same form after taking complements. These are the
first 2·4·4·3=96 charts in main.

### A special pair involving the fifth point

Assume there is no special pair inside the four points,
otherwise the preceding calculation suffices. Transpose
and relabel to make the fifth point −x. This is possible
since swapping pairs and reversing both orientations act
transitively on the four points. The pair x,−x is alone
in the special row. It must therefore link by its column.

Write d'=(1+x)/(1−x), denoted by d in this part of the
code. It is different from 0,1,−1. The five complements
divided by 1−x are

    1, t, −t/s, −1/s, d',       2t=d'−1−(d'+1)s.

A link to an old pair requires d' to be a quotient of two
of the first four numbers. A link to another new pair
requires d'² to be one of the middle three numbers. The
full list is

    d' ∈ {t, 1/t, −t/s, −s/t, −1/s, −s, −1/(st), −st},
    or d'² ∈ {t, −t/s, −1/s}.

Use d' as parameter and solve for s. The code lists the
three cases t=d',1/d',d'² first, followed by
s=−1/d',−d',−1/d'². For u=d' or d'² the equation u=−t/s
gives s=(d'−1)/(d'+1−2u). The case d'=−s/t gives
s=d'(d'−1)/(d'(d'+1)−2). The numerators exclude any lost
solutions at vanishing denominators. For d'=−st discard
s=−1 and take s=2d'/(d'+1). The last case d'=−1/(st)
gives both roots of

    d'(d'+1)s² + d'(1−d')s − 2 = 0.

These 11 charts reconstruct x=(d'−1)/(d'+1), y=s+1−x.
They include redundant cases that are removed by the
point validity tests.

### Two collisions in the same block

Their four-point supports share exactly three points.
Each collision orders that triple as (a,b,c) satisfying

    a=c(a+b−1).

Indeed one pair is entirely inside the triple and we orient
it so that the third point is c=a/(a+b−1). This specifies
the fourth point b/(a+b−1) as well. A transposition cannot
give a second ordering: swapping a,b forces equality of
the two, swapping b,c forces (a−1)(b−c)=0, and swapping
a,c gives a+c=ac by subtraction after division, forcing
b=0. Thus the other ordering is cyclic. Choose the order
of the two collisions so the second ordering is (b,c,a).

With s=a+b−1 the second equation b=a(b+c−1) becomes

    (s−1)a² − s(s+1)a + s(s+1) = 0.

The last chart takes both roots and uses the five points
a,b,c,b/s,ca/b. In particular when the two collisions are
in one block, the test needs a missing matching only for
the first collision in this chosen order.

## 5. Exact verification procedure

All equations use GMP rational polynomial arithmetic.
The chart parameter ranges over the complex numbers.
The two quadratic charts store expressions A+Bθ with
θ²=D, the discriminant, and use the quadratic formula.
Both discriminants have a simple zero at parameter zero,
so neither is a rational-function square. The leading
quadratic coefficients are nonzero on the required domain.
All other charts have B=0.

For each point numerator, denominator, exclusion of one
and pairwise difference the checker records a nonvanishing
test. On each axis it makes one special test per pair and
an orbit equality test for every two pairs: for ratios
r,t the latter checks (r−t)(rt−1)=0. It clears denominators
only on the valid domain. The ten pair indices are

    xy, zw, xz, yw, xw, yz, x5, y5, z5, w5.

A test vanishing identically is recognized by zero norm
A²−DB². Otherwise its exceptional parameter values are
roots of that norm, or simply of A on rational charts.
In addition to the generic case the code partitions the
union of these finite root sets as follows.

* The function split maintains square-free, pairwise coprime
  factors. It splits previous factors by gcd with the new
  polynomial, strips repeated shared factors and inserts the
  square-free part of the remainder. Pure parameter exclusions
  are stripped first. The B coefficients are included in the
  partition, so zero versus nonzero is constant on each part.
* At an exceptional parameter a test with nonzero norm is
  false as an equality. Zero norm and B=0 gives equality on
  both branches. For zero norm and B nonzero, equality selects
  θ=−A/B. Choose the first such test as pivot and further
  split by gcd on whether each other selected value equals
  the pivot, using cross multiplication. The values are
  either equal or opposite since their squares are D.
  Both signs are tested, including coincident roots when
  D=0. If no pivot exists, signs cannot affect any test.
* After removing invalid points, union of linked pairs gives
  connected components. Sharing both axes counts a collision.
  verify checks the conditions in §3 and exits on failure.

This treats entire algebraic sets of parameters with identical
test outcomes. The 1,737 cases are branches counted with
repetition, not a count of distinct complex supports.

## 6. Replay and limits

Run `sh replay.sh` with C++17, GMP development headers and
UBSan. The [recorded output](check.txt) includes the exact
check above and an independent enumeration of all five-point
supports off 0,1 in F_37 and F_61.

The latter checks full collision-free blocks by the enlarged
corner test and records exceptions to the one-collision
matching rule. There are **12 exceptions modulo 37** and
none modulo 61. These are failures of a sufficient pattern
test over a different field. The characteristic-zero gcd
partition does not transfer to arbitrary small primes.
No finite-field sharp norm conclusion is drawn from the
enumeration.

For larger supports, (1) still permits any empty submatrix,
and missing pairs can be used in disjoint groups as in §1.
The chart coverage in §4 relies on having only one point
outside a designated collision.
