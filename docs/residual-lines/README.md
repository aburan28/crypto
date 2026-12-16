# Rank-two residuals in the affine covariance

We continue [RI #8216](https://github.com/isogeny-labs/crypto/pull/8216),
[AF #8215](https://github.com/isogeny-labs/crypto/pull/8215) and
[BD #8214](https://github.com/isogeny-labs/crypto/pull/8214).
Work over Z/N for prime N, b=N^(1/4), in the critical window of AF.
The vector spaces in the proof are real. This preserves rational
ranks of the multiplicity rows.

**Results.** We remove the common intersection term through dimension
two and control all quadratic products of pair losses and common
intersections in that sector. For one vector plane and two directions,
we remove the leading primitive term whenever the intersection point
belongs to a prescribed short list on the plane. We give the exact
remaining covariance test in §6. It still involves primitive
relations. A vanishing result for all rank-two residuals is open.

## 1. Setup

At a uniform base of k−3 letters and two distinct uniform target
sums t,w, take the spaces U_i of BD §2 at each possible new label i
for each target. Use the rows introduced by i alone, eliminate its
column with one pivot and take the span modulo the old rows. Use zero
for an old label or no pivot. Call the base and targets the environment.
The labels are u,v uniform distinct and z=(1−r)u+rv with independent
uniform r≠0,1. Write

    D(G)=√N ‖E[G | r]−E G‖₂.

At one target let A_{ij}=dim(U_i∩U_j), T=dim(U_u∩U_v∩U_z),
and L=Σ dim U_i−dim Σ U_i over the three positions. The dimension
P of the relation kernel modulo pair relations equals
L−Σ A_{ij}+T by AF §5. Write K=P−T. When combining targets, sum
each of these variables over the targets before forming products.
AF's statistic is

    Z = (a + Σ_i h(i)/b) K + (d/b) Q,
    Q = L²−Σ A_{ij}² = K² + 2K Σ A_{ij} + 2Σ_{e<f} A_e A_f,

where e,f run over different position pairs. At each fixed smooth
cutoff η the environment coefficients a,d are bounded and the
one-label h is polylogarithmically bounded off a superpolynomial
exception by RI §1. AF permits discarding terms of D=o(1).

Call a nonzero one-dimensional vector space a point and a
two-dimensional vector space a line in projective terminology.
Except in §5 the dimension tests below concern the spaces at a
single target or both as indicated. All label restrictions are
chosen from the environment before sampling the three positions.
Any bounded product of one-label weights, even with polylogarithmic
growth, is allowed in the estimates with power savings below.

We use the RI §2 Hilbert estimate. For a representation
G=⟨H(u,v),f(z)⟩ the frozen-environment D is at most a constant
times ‖H‖₂ ‖f‖₂, with independent uniform arguments in these norms.
The same holds on any cut into two positions and one singleton.
Average the cost over environments. Direct sums and triangle
inequality allow sums of costs. Tensor products on the same cut
allow multiplying by a further factor with pointwise norm bounds
α,β at additional factor αβ. In particular an event of independent
label probability p has cost ≤√(N p) by singleton label coordinates.
When defining representations on all labels one may set arbitrary
values on repeated labels, which the affine triples never use.

Here are two sampling consequences, valid for subspaces selected
inside U_i. The independent-label probability of a positive pair
intersection is O(1/b) in expectation by BD (6) at s=2, allowing
1/N for repetitions. The maximum label mass ρ of nonzero chosen
spaces contained in any vector flat of dimension ≤3 satisfies
Eρ=O(b^(−1/2)). Indeed a uniform s-set contributes conditional
expected rank loss at least sρ−3 and we take s=floor(√b) in
BD (6). The same bound holds for the maximum mass of spaces
**containing** a point. Select that point inside each such space
and use the same argument.

## 2. Weighted concurrency

For T we may first restrict to labels of dimension one or two.
Replace each dimension-one space by its direct sum with a private
new direction for that label. Pair and triple intersections for
distinct labels are unchanged. Use a generic projection to vector
dimension four preserving all ranks up to four and the incidences
of the finite configuration. In particular skew lines remain skew,
and two distinct meeting lines keep their unique point. Membership
of that point on another line is preserved. Coplanarity of any
subfamily is preserved by the four-vector rank test. An affine
chart can retain all meeting points. Repeated lines are weighted
by the number of labels divided by N.

With three equal lines T=2 and the all-equal test costs O(√ρ)
by grouping the singleton by its line and requiring the pair
to agree. With exactly two equal lines T=1 precisely when the
third meets them. Use one repeated role as singleton. The pair
must consist of distinct meeting lines and prescribes the singleton
line. Its expected cost is O(b^(−1/2)) by the pair bound and Jensen.
We turn to three distinct lines with a common point.

### Rich points

Restrict to lines of mass ≤1/n. Count points incident to lines
of restricted total mass ≥τ, for τ≥C/n. The count is at most

    C' [ 1/(√n τ²) + (ρ+log(n+1)/n)/(n τ³) + 1/τ ].             (1)

Here ρ bounds the mass of lines in a plane. The real point-line
incidence theorem of Guth and Katz in the form used in RI §4
bounds incidences of M points and J lines with at most s coplanar by

    O(M^(1/2) J^(3/4) + M^(2/3) J^(1/3) s^(1/3) + M + J).

Comparing with MR for R sufficiently large bounds the number of
R-rich points by O(J^(3/2)/R² + Js/R³ + J/R). Sample each line
independently with probability n times its restricted mass. Each
heavy point gets ≥nτ/2 lines with probability ≥3/4 for C large.
With probability ≥7/8 there are O(n) sampled lines and at most
O(nρ+log(n+1)) coplanar. A coplanar pair determines its plane,
so condition on each selected pair and use Chernoff for the
others, summing the pair selection probabilities ≤n². As in RI,
take expectations on the good event to obtain (1).

### Three mass ranges

Bin the three line weights dyadically. Use n the smallest parameter
among bins (1/(2n),1/n], and the corresponding role as singleton.
Measure point masses with all lines of weight ≤1/n. For n<b^(1/8)
the cost using singleton line categories is at most √(2n) and is
zero unless ρ≥1/(2n). Its expectation is O(n^(3/2)/√b).

For larger n set τ₀=b^(1/32)/n and τ₁=n^(−11/20). With singleton
line categories the squared cost is ≤2n times the independent
probability of the event, since every compatible singleton line
has weight >1/(2n).

* Below τ₀ the pair must meet and the third line has conditional
  probability ≤τ₀ of passing through the meeting point. This gives
  expected squared cost O(nτ₀/b).
* Between the cutoffs use dyadic bins [τ,2τ), clipped to the range.
  The squared cost is bounded by a constant times nτ³ times (1),
  hence by O(√n τ + ρ + log(n+1)/n + nτ²). This saves a power
  in expectation.
* Above τ₁ sum separately over points in each bin. At a point
  the three membership indicators cost O(τ^(3/2)), also requiring
  distinctness. To see this, take a distinct pair and subtract
  equality of the singleton with either endpoint using line
  categories. Thus (1) gives cost
  O(1/√(nτ) + 1/(nτ^(3/2)) + √τ). For the last term use the
  maximum mass through a point, whose expectation is O(b^(−1/2)).

All bin counts are polylogarithmic, giving D(T)=o(1) with a power
saving under the dimension restriction.

## 3. Multiplying concurrency tests

We show D(T T')=o(b) for any two allowed arrangements, and the
same for T times a rank-two pair loss. For distinct concurrent
lines bin the total mass through the meeting point in [τ,2τ).
Below b^(−9/8) the event has expected probability O(b^(−17/8))
by the meeting-pair bound. Even after further bounded restrictions
the individual-label cost is O(b^(15/16)) in expectation.

On a heavier bin any cut has a representation with pointwise pair
norm O(1) and singleton norm O(τ^(−1/2)). The pair gives the
meeting point. List on the singleton line those points where
that line supplies at most half the mass. There are ≤2/τ such
points because other lines meet it at most once. For points
with a dominant line, use instead the coordinate of that line,
with a unit vector at the singleton. Subtract coincidences of
the singleton with either endpoint. This proves the assertion.
It allows a bounded pair multiplier by choosing the appropriate
cut. For two heavy-bin tests the first pair norm is supported on
a meeting event of expected probability O(1/b). Hence the tensor
cost in expectation is O(b^(9/8)/√b)=o(b).

For repeated-line cases write the test as equality of a pair
times a bounded pair test, subtracting or adding all-equal cases.
Equality has bounded pointwise factors on every cut. With a
distinct concurrency test use its cut for the other pair.
With another repeated-line case or a pair multiplier, what remains
after factoring out equalities is a product of two pair tests.
For repeated-line cases the remaining tests are line intersections.
The needed estimate is supplied next.

## 4. Overlapping pair losses

For at most N distinct real projective lines in dimension three,
the intersection matrix has an inner-product representation whose
two maximum vector norms have product

    O(N^(1/3) √log N).                                          (2)

This estimate is independent of multiplicities when labels repeat
a line. Equality corrections also have bounded cost. By the
private-direction embedding of §2 it therefore applies to A_{ij}
for dimension ≤2, using an extra equality for identical planes
and zero masks for zero spaces.

Here are details. Put M=ceil(N^(2/3)). While possible remove a
group of M lines in a plane, through a point, or on a regulus
(a smooth doubly ruled quadric). Internal intersection matrices
cost O(1) by equality or the two rulings. For the rectangular
matrix against later lines:

* In the plane case, outside lines in the plane give all ones.
  Each other line determines a point on the plane. For points on
  ≤√M group lines use line coordinates, giving cost ≤M^(1/4).
  Each group line contains O(√M) points on more than √M group
  lines since its M−1 partners can meet it only once. For these
  use point coordinates, again at cost O(M^(1/4)).
* The concurrent case follows by projective duality interchanging
  planes and points and preserving intersection of lines.
* On a regulus, other lines on the surface use the two rulings.
  Lines off the surface meet it in at most two points, each on
  at most two group lines. This costs O(1).

For all rectangles together use separate coordinates per group,
with row vectors of norm ≤1 and column norms O(M^(1/4)) after
rescaling. A row occurs in only one group, a column in ≤N/M.
This costs O(√(N/M) M^(1/4)). Add the transpose for reverse order.

For the remaining lines use the Guth–Katz line intersection
theorem (*On the Erdős distinct distances problem in the plane*,
the bound for intersecting line pairs with bounded concurrency,
plane and regulus occupancies). In its square-root regime J lines
with each occupancy O(√J) have O(J^(3/2) log(2J)) intersecting
pairs. A generic affine chart keeps all intersections finite.
We detail the sampling reduction to our regime. Every subfamily of
s remaining lines has O(s M log N) intersecting pairs. This is
trivial for s≤C M log N. Otherwise retain independently with
probability p=(s/M²)≤1. The mean count is (s/M)², and each
occupancy has mean ≤s/M. With failure ≤N^(−10) the count is
within a factor two of its mean and every occupancy is O(s/M)
by Chernoff for C large. Only polynomially many carriers need
testing. Two intersecting lines determine a plane and a point,
and three pairwise skew lines determine a regulus. A regulus
carrying five or more lines has three in one ruling. Divide the
expected sampled pair count by p² to get the stated bound.
Thus successive removal of a minimum-degree line gives an
orientation of maximum outdegree O(M log N). Represent outgoing
neighbors by their indicator vector against unit line coordinates
and add the transpose and diagonal. This costs O(√(M log N)),
proving (2).

For a product of two different pair losses take the endpoints
of one as the pair side. Its expected squared norm as a scalar
is O(1/b). Tensor with (2) on the other two positions to obtain
expected cost O(N^(1/3) √(log N/b))=o(b). A product on the same
pair alone has zero centered average. This completes §3 and
controls all products of pair losses on the six-space sector.
The argument also handles one higher-dimensional pair loss as
the scalar side if its partner has rank ≤2, by truncating on the
polylogarithmic degree bound.

## 5. Primitive relations of dimensions (2,1,1)

Suppose the first space is vector plane A and the others are
directions y,z. The primitive dimension is exactly one if y,z
are distinct, both outside A and their secant meets A. Otherwise
it is zero. Indeed modulo A the two surviving directions must
coincide, and a relation already on the pair y,z must be excluded.

Choose for every plane label a list of at most log^C N distinct
directions in it, for fixed C. The lists may depend on the entire
environment but not on the other tested labels. We claim that
the primitive indicator with meeting point on this list has
D=o(1). For one listed point p, use the distinct collinearity
test on p,y,z from RI §4. Its cost tends to zero with a power
saving. The arrangement assigns p at the plane role and the
original directions at the point roles, using disjoint label
types. Missing list entries give zero. Subtract cases where
both y,z lie in A. These corrections matter since every secant
inside A passes the collinearity test when p is different from
its two endpoints. For a secant not contained in A only one
listed point can contribute.

The following correction estimate uses the fact that two distinct
directions y,z determine the vector plane A uniquely.

Bin the masses of directions y,z as in §2, with y in the heavier
bin (1/(2n),1/n]. Measure μ(A) by the total mass of direction
labels in A of individual direction mass ≤1/n.

* For μ(A)≤b^(1/4)/n, use singleton y categories. The pair of
  plane label and z must be incident, with expected probability
  O(1/b) by §1. It lists at most 2b^(1/4) eligible directions y.
  All exclusions involving p are read on this pair and the
  listed direction. The expected squared cost is O(b^(−3/4)).
* Otherwise bin μ(A) in [τ,2τ). The probability that independent
  distinct directions y,z in the bins determine a line of this
  mass is O(log(b)/b) in expectation. Indeed a third direction
  in the restricted arrangement, different from both, has
  available mass ≥τ−2/n≥τ/2 for large b. Apply RI (3) to
  distinct collinear triples on lines of mass ≤2τ. For the
  factorization take the plane label as singleton and use
  its projective line as category. The pair specifies that
  line. To exclude p=y or p=z use coordinates (line,point),
  one unit vector on each side. The pair norm thus gains the
  square root of the stated probability.

Summing polylogarithmically many bins and list entries proves
the claim. In particular a diffuse primitive obstruction in this
case must survive deletion of every such list. No hypothesis
of independence of the residual directions has been used.

## 6. Remaining test

On the sector S where all six dimensions are ≤2, define P* by
summing over targets the primitive dimensions after the following
deletions. Delete the all-at-most-one cases by RI §4 and the
listed (2,1,1) cases and permutations by §5. Preserve full P in
the quadratic terms. Replace Z on S by

    Z* = (a + Σ_i h(i)/b) P*
          + (d/b) [P² − 2PT + 2P Σ A_{ij}].

Off S retain Z unchanged. All restrictions defining S are
one-label masks. Expanding §1's expression, the differences have
D=o(1) by §§2–5, including the terms T², T Σ A and overlapping
pairs. The leading linear removals at either target also apply
independently off S when its own three dimensions meet the tests.

For independent replicas sharing only r, the third Johnson
variance vanishes exactly when

    limsup_{η↓0} limsup_{N→∞} N Cov(Z*,Z*') = 0.

This follows directly from AF (3) and the triangle inequality.
The correction still includes products of primitive terms with
other interactions, even for a listed direction. Remaining
linear terms include unlisted secants and primitive relations
with two or three vector planes. A coplanar pencil illustrates
why concurrency alone cannot determine P. Three distinct lines
through a point in a projective plane have L=3, three unit pair
losses and T=1, hence P=1. If they span projective three-space
instead, L=2 and P=0. Higher-dimensional sectors and the other
Johnson degrees also remain open.

## 7. Native checks

Run `sh replay.sh` with C++17 and UBSan. [check.cpp](check.cpp)
constructs 15 rational directions from nonzero binary four-vectors
and the 55 distinct projective lines they span. It tests the
(2,1,1) formula and listed-point subtraction using two generators
per line, then enumerates ordered line triples. For intersecting
distinct lines the search for a common vector in the first
line's two generators includes a nonzero solution by the signed
three-row minors of the four-column intersection system (binary
3-by-3 minors have magnitude ≤2). [check.txt](check.txt) records
both coplanar pencils and noncoplanar concurrent triples. These
are finite linear algebra checks. They do not test asymptotic
incidence estimates.
