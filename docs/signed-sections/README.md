# Signed incidence tests on nested partitions

We continue [LS #8224](https://github.com/isogeny-labs/crypto/pull/8224)
using [CS #8220](https://github.com/isogeny-labs/crypto/pull/8220)
and [RW #8219](https://github.com/isogeny-labs/crypto/pull/8219).

**Theorem.** For every fixed ε>0, the full linear primitive
(2,1,1) statistic has D=o(1) in bins with

    n ≤ b^(12/7−ε).

LS reached 17/11. A single signed approximation with the LS
partitions gives 8/5. We gain further by using the quadratic
equation for plane coordinates and charging each refinement
only on the preceding error set. The theorem leaves larger
bins and the quadratic correction open.

## 1. Inputs

Use LS §§1–2. For prime N put b=N^(1/4). The environment
includes a uniform base of k−3 letters in Z/N in the critical
window k ≍ √N and the targets. At one target take multiplicity
rows of unordered triples with repetition. For each new letter
eliminate its column by one pivot among its new rows and take
the residual span modulo old rows, zero for old letters or
no pivot. Use real ranks. Each type is an actual residual
space, with mass μ equal to its number of labels divided by N.
Take one bin per role of masses (1/(2n_i),1/n_i], n=min n_i.

A hit uses a rank-two A and distinct rank-one y,z outside A
with span(y,z) meeting A in rank one. The tested labels are
uniform distinct u,v and (1−r)u+rv, r independent uniform off
0,1. For a statistic G write

    D(G)=√N ‖E[G | r]−E G‖₂.

Below masses use independent labels conditional on the environment.
We suppress polylogs from the allowed one-label weights. All
savings are powers, allowing these weights, bounded environment
factors, all plane positions, both targets and the bin sum.

Project generically to vector dimension four preserving all
ranks up to four on the finite configuration. Encode A by the
wedge of a basis and points by representatives. Let T be their
trilinear exterior product in top degree, in role dimensions
6,4,4. Its zero indicator Z is dependence. The three pair
defects (point equality or either point in A) have union
negligible in D by LS §2, including the contained-secant
correction. Thus it suffices to treat Z on these bins.

We use the following estimates from LS §1.

* For a bounded table supported on independent mass p, reading
  only a category of the singleton and actual labels of the
  other pair, the cost is O(E√(K p)) for ≤K categories.
  Indeed in the Hilbert estimate give the singleton its unit
  coordinate divided by the square root of category mass,
  and the corresponding pair entry the table value times that
  square root. The mean squared norms are ≤K and O(p).
  A general bounded type table can use K≤2n on the heaviest bin.
* A measure on dependent triples of distinct labels with every
  pair marginal ≤1/N² per ordered label pair has expected total
  O(log(b)/b) by RW (2). Also E Pr(Z | environment)=O(1/b)
  by the sampling estimate on three labels, allowing repeats.
* On a uniform s-set, s≤b, the expected rank loss is O(s²/b),
  also on subspaces selected inside the residuals before the
  draw (CS §1). Rank loss is summed dimension minus span rank.

## 2. The signed approximation

Partition the types of each role into pieces. For actual inputs
x_i let V_i be the span of the encoded vectors in their piece.
All choices depend only on the environment. Suppose that for any
two fixed actual inputs, the mass of zeros in the remaining
role on pieces where the query is not identically zero is ≤q.
Use the same positive, possibly random q for all roles.

For a subset J of the three roles let U_J be the indicator
that T vanishes identically when inputs in J range over their
V_i, the others remaining fixed. Thus U_empty=Z. Set

    S = Σ_i U_{i} − Σ_{i<j} U_{i,j} + U_{1,2,3},
    L = Z−S = Σ_J (−1)^|J| U_J.

Each term in S reads only a category in any one role from J.
Its support is contained in Z. For the LS partitions with
λ=b^(−2x) this alone gives cost O(b^(5x−1/2)), since no role
uses more than O(λ^(−5)) categories.

**Fiber lemma.** With any two inputs fixed the support of L
has remaining mass ≤49q. To see this for role i, pair the
terms indexed by J and J∪{i} for J avoiding i. A nonzero
difference requires U_J=1 and U_{J∪{i}}=0. For the other
two roles replace each varying span by a basis of at most
six actual vectors, retaining the fixed inputs elsewhere.
Multilinearity gives a pair of these vectors making a query
nonzero on V_i and zero at x_i. The candidate list depends
only on the two fixed inputs and their pieces. Over all J
its size is at most (1+6)². The hypothesis bounds the mass
by q per candidate, summed across all pieces at once.

If p is the support mass of L, restrict to distinct labels
and divide the restricted measure by 49q. The second input
in §1 and Cauchy give

    E√p ≪ √(E q · log(b)/b) + N^(−1/2).                         (1)

Here the repeat probability is ≤3/N. Tables before splitting
off repeats still depend only on types. With the LS bound
E q ≪ b^(−1/2−x), (1) and K≤2n prove the stated intermediate
exponent 8/5 by taking x just below 1/10.

## 3. A nested construction

Use successive budgets R=1,2,4,... with R≤b^(3/7).
We construct partitions with

    K_point ≪ R³,     K_plane ≪ R⁴,     E q ≪ 1/√(Rb).           (2)

All claims hold for any finite initial segment. Use deterministic
ties and retain previous extractions as the budget increases.

### First extraction

In each role repeatedly take a query from two actual inputs
of the other roles with largest remaining mass of zeros,
excluding dependent pairs. Remove those zeros as one group.
Stop after R groups in total or when no positive choice
exists. Keep the remainder as one piece. When doubling R,
continue the same sequence. A nontrivial point query extracts
points in a vector three-flat. A nontrivial plane query extracts
lines meeting a fixed secant, so each removed label has a
direction in a vector two-flat. These statements hold in
original space by rank preservation.

Write M for the total removed mass in this role. Choose one
such direction in each removed label, and zero elsewhere.
The span has dimension ≤3R, so on a uniform s-set the expected
rank loss conditional on the environment is at least s M−3R.
Take s=floor(√(Rb)). The sampling bound gives

    E M ≪ √(R/b).

The maximum remaining nontrivial query mass is ≤M/R by greed,
also if extraction terminated early. Dependent pairs give
identically zero queries. Each extracted group lies in a
proper linear hyperplane in the encoded space.

### Refining each group

A node has fixed initial mass m and fixed vector span W of
dimension d. For a point node give it index d−1. For a plane
node let Q be the Plücker quadratic in wedge coordinates,

    Q(p)=p12 p34 − p13 p24 + p14 p23.

It vanishes on all encoded planes. Give the node index d−1
if Q vanishes identically on W and d−2 otherwise. These
indices are nonnegative since the vectors span W. The initial
point groups have index ≤2. Initial plane groups have index
≤3 since d≤5 and totally isotropic subspaces have dimension
≤3 by nondegeneracy of the polar form (W lies in its orthogonal
complement).

If Q restricted to W is nonzero and factors into real linear
forms, split the entire node along those two kernels, assigning
overlap to one side. Each child has smaller dimension and
index no greater than its parent's. This split is fixed once
and has at most two children. Otherwise extract successively
from the node's current remainder any proper subspace of W
carrying ≥m/R of remaining mass. Use its points as a child
with their actual span. Continue until no such choice exists.
Keep the final nonempty remainder as one piece. Apply the
same construction to each child. On increasing R resume
extraction on the previous remainder with the same initial
m and W, and refine earlier children too. This only subdivides
old pieces. In dimension one no extraction is necessary.

Each ordinary extraction strictly lowers the index. The only
case needing a check is when Q on W is nonzero and irreducible
over the reals but vanishes identically on a child. That child
has codimension at least two, since vanishing on a hyperplane
would give a linear factor by choosing coordinates adapted
to the hyperplane. Thus a path from a node of index j has
at most j ordinary branchings of degree ≤R. All other splits
are binary, and total depth is bounded by the dimension.
Counting remainders as well gives O(R^j) pieces per initial
group of index j. Multiplying by R gives the counts in (2).

For any query nonzero on a remainder's span, its zeros there
lie in a proper subspace of the fixed W and have mass ≤m/R.
At each depth node masses sum to at most M. Thus one may
take q=1/N + 7 Σ_roles M/R, including the first remainder.
This proves (2), also for mixed stages where some roles have
already doubled, with absolute constants adjusted.

## 4. Charging increments

Start at R=1 where S costs O(b^(−1/2)) by §1. At each doubling
refine one role i at a time. The difference of successive L
tables depends only on the **new category** in role i and the
other actual inputs. Indeed terms with i outside J cancel,
and the old category is determined by the new one. The
difference is supported on the union of the two residual
supports. Apply the category estimate to the whole difference,
then (1) to each support separately. This costs at most

    C R² [(Rb)^(−1/4) b^(−1/2) √log b + N^(−1/2)]
      = C [R^(7/4) b^(−3/4) √log b + R²/b²].                    (3)

This step uses cancellation before estimating norms. Bounding
the individual U_J increments by dependence alone loses the
previous-stage gain.

Take the largest dyadic R≤b^θ for fixed 0<θ<3/7. All changes
in (3) sum to a power saving. The final L costs by (1)

    O(√n [b^(−3/4−θ/4) √log b + b^(−2)]).

For n≤b^(12/7−ε), choose θ sufficiently close to 3/7 from
below, so 3/2+θ/2>12/7−ε. The initial S, the changes of S
(which are negatives of the changes of L), and the final L
sum to Z. This proves the theorem.

At the limiting budget the plane category count R⁴ and the
available n reach the same exponent. The point count still
has slack. An improvement would follow from fewer plane
categories at the same partial-query mass, or a better
estimate of which plane refinements are visible to point pairs.

## Checks

Run `sh replay.sh` with C++17 and UBSan. See [check.cpp](check.cpp)
and [check.txt](check.txt). These finite checks test the algebra
and nesting implications independently of the random rank bound.

The fixture enumerates coordinate subspace restrictions of Q,
including factored sections, and 55 distinct planes from pairs
of nonzero binary four-vectors over the reals. On all 12,375
triples it computes the eight universal indicators by exhaustive
grouping at 19 nested stages. It checks the weighted fiber
bound, cancellation and constancy of each change on new
singleton categories. The test partitions are prescribed
refinements, so they do not test the asymptotic greedy counts.
