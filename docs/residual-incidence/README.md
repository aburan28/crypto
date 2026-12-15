# Removing rank-one residuals from the affine covariance

This continues [AF #8215](https://github.com/isogeny-labs/crypto/pull/8215)
and uses the rank and sampling bounds of
[BD #8214](https://github.com/isogeny-labs/crypto/pull/8214).
The setting is the third Johnson component of critical additive
triple-profile rank gaps in Z/N, N prime. Write b=N^(1/4),
k=floor(m+xb), with x fixed and m the median first dependence at
one sum. In particular k ≍ b². All ranks are rational, unchanged
over the reals.

**Result.** In AF's shared-ratio covariance one may set the entire
statistic to zero whenever all six residual spaces have dimension
at most one. This includes primitive relations between three
different directions. More generally we remove any bounded direct
sum of line arrangements on the part of the sample where that
decomposition applies, as specified in §6. We bound the terms
linear in the connected loss separately at each target, regardless
of the other target's dimension.

The argument uses the real three-dimensional point-line incidence
theorem, the block design bound and Fourier orthogonality. The
incidence theorem controls an intermediate range of line weights.
The block design bound controls very light lines, where counting
the incidence of a singleton with every possible line would be
too expensive.

## 1. Statistic and required precision

Take a uniform (k−3)-set B and uniform distinct sums t,w. For each
sum take multiplicity rows of all unordered triples with repetition
from B at that sum. For every possible new label u, consider the
new rows when only u is added. Eliminate their u column with one
pivot, and take the span of the resulting rows modulo the old row
span. Call it U_u at this target, zero if u∈B or there is no pivot.
Given B,t,w, generate labels

    u, v uniform distinct,    z=(1−r)u+rv,     r uniform off 0,1.

For A a subset of these three positions put

    L_A = Σ_{targets} (Σ_{i∈A} dim U_i − dim Σ_{i∈A} U_i),
    L=L_{123},   K=L−Σ_{i<j}L_{ij},   Q₂=L²−Σ_{i<j}L_{ij}².

The relevant AF statistic at fixed smooth cutoff η is

    Z = a K + b^(−1) [(Σ_i h(i)) K + d Q₂].

Here a,d are bounded functions of B,t,w and h is a one-label
function with bounded moments of every fixed order by the pair
matching tail. More specifically h is a bounded linear combination
of single-insertion row-count and defect increments, so off a
superpolynomially rare base event its maximum is O_η(log² N)
simultaneously for all labels. This follows by the matching tail
and a union bound over pair sums. All statistics have polynomial
worst-case size. We use

    D(G) = √N ‖E[G | r] − E G‖₂,

where the norm is over r. AF (1)–(3) show that terms with D=o(1)
can be removed in the third-component test, since b⁴=N and the
original D(Z) is bounded at each fixed η. All limits here take
N to infinity first.

## 2. A Hilbert space estimate

Freeze the base and targets. Use normalized L² norms on labels
and independent label pairs. Write D₀ for the same functional as
D with the environment frozen. If

    G(u,v,z)=⟨H(u,v),f(z)⟩,

with real Euclidean vectors of any finite length, then

    D₀(G) ≤ [N/(N−1)] √(N/(N−2)) ‖H‖₂ ‖f‖₂.                 (1)

Indeed for independent u,v, scalar Fourier inversion minus the
product of means gives Σ_{s≠0} Hhat((r−1)s,−rs) fhat(s).
Cauchy–Schwarz and Parseval bound the sum of squared errors
over r by ‖H‖₂² ‖f‖₂² since the frequency pairs are distinct.
Removing the diagonal subtracts a constant in r before rescaling.
Sum the scalar estimates over coordinates and use Cauchy–Schwarz
again. Roles can be permuted because reordering acts bijectively
on the allowed ratios. We always have D(G)≤E D₀(G).

Call the norm product on the right of (1) the cost of a
factorization. Costs add for sums as an upper bound. Any product
of bounded one-label weights can be absorbed in the factors,
multiplying cost by at most the product of their sup norms.
Two representations with the same singleton role can be multiplied
using tensor products. In particular if the second has pointwise
norm bounds A,B, its extra cost factor is at most AB.

A useful special case for an indicator is to index f by a category
of the singleton, with one unit vector per category. Given the pair,
let H list the compatible categories. Its squared norm counts them.
Using individual labels as categories always gives cost ≤√(N P)
where P is the probability of the event on independent labels.

## 3. Two implications of rank sampling

Work at one target. We may use **any** assignment of a line
V_u⊆U_u or zero to each label, determined before u,v,z are drawn.
Subsequent restrictions by label are allowed. For a nonzero V_u
call its direction a point in real projective space. A projective
line corresponds to a two-dimensional vector space. Probabilities
and masses count labels divided by N, so repeated points have
their full multiplicity.

Write ρ for the largest mass in any vector subspace of dimension
at most three, counting only nonzero V_u. Then

    E ρ = O(b^(−1/2)).                                         (2)

Indeed a uniform s-set of labels gives expected rank loss at least
sρ−3 conditionally on the arrangement, from the points in a
maximizing flat. This loss is bounded by the loss for U since
relation kernels embed. Use BD (6) with s=floor(√b).

For any family of unordered label triples of distinct collinear
points with at most q edges per label pair, even selected using
the environment, its expected size is

    O(q N² log(b)/b),                                          (3)

for deterministic q≥1. To check this extension of BD §3, maximize
the sum of edge losses on subspaces of V minus λ times their total
dimension D_λ. The optimizer has joint rank ≤6q D_λ/λ by BD (2).
Testing a uniform s-set gives
(s/N−6q/λ) E D_λ ≤ C s²/b. On 24qN/b≤λ≤qN use
s=ceil(12qN/λ), obtaining E D_λ≤C q N²/(λ b).
Elsewhere D_λ≤N, and the objective is zero beyond qN. Integrate
as in BD (7). Every edge has loss one at the original arrangement.
No independence of selected edges is needed. Thus triples on lines
of mass ≤τ in any restricted arrangement have expected independent
label probability O(τ log(b)/b) for τ≥1/N, by taking q=ceil(Nτ).
Here and below restrictions must apply to all three points when
using the restricted mass.

## 4. Distinct collinear points

We prove that the indicator P of three distinct collinear nonzero
points has D=o(1), with a power saving even allowing fixed powers
of log N in one-label weights. The same applies to any restriction
to specified point-mass classes for the three roles.

### Incidence input

We use the real three-dimensional Guth–Katz point-line incidence
bound in the form stated by Sharir and Solomon, *Incidences between
points and lines in three dimensions*. For M points and J lines
with at most s lines in any plane it is

    O(M^(1/2) J^(3/4) + M^(2/3) J^(1/3) s^(1/3) + M + J).

We also use the planar Szemerédi–Trotter theorem. Consequently
for M points with at most A coplanar, the number J of lines
with at least R points is, for R above an absolute constant,

    O(M²/R⁴ + M A/R³ + M/R).                                  (4)

In fact s=O(A²/R³+A/R) by the planar bound. Compare RJ with
the incidence bound and absorb O(J). The second term then gives
O(M A/R³ + M √A/R²), and the latter summand is bounded by
the other terms via the geometric mean. These estimates apply
after a generic linear projection of the original vector space
to dimension four and choice of an affine chart. On the finite
set of directions all ranks of at most four representatives
are preserved by avoiding finitely many proper algebraic conditions.
This preserves point equality, collinearity and coplanarity.
Lower dimensional configurations embed as well.

Restrict to points of individual mass at most 1/n, for a power
of two n≤N. Give each line its restricted total mass. For τ≥C/n
the number of lines of mass ≥τ is at most

    C' [1/(n² τ⁴) + (ρ+log(n+1)/n)/(n τ³) + 1/τ].             (5)

To see this, sample points independently with probabilities n
times their restricted masses. Each heavy line gets at least
nτ/2 points with probability ≥3/4 by Chernoff for C large.
With probability ≥7/8 there are ≤C' n points and at most
C'(nρ+log(n+1)) in any plane. For the latter, union bound over
sampled noncollinear triples defining planes. Conditional on these
three selections the remaining mean on that plane is ≤nρ, and
the sum of triple selection probabilities is ≤n³. Likewise use
sampled pairs for collinear subsets and allow singleton sets.
Thus each heavy line is counted with probability bounded below
on the good event. Apply (4) there and take expectations.

### Three ranges

Split each nonzero point mass into dyadic bins (1/(2n),1/n].
Fix bins for the three roles. Let n be the smallest bin parameter
and choose the corresponding role as singleton. Use the restriction
to all points of mass ≤1/n to measure line masses, keeping the
individual bin tests as extra role indicators. The singleton has
at most 2n possible points. If n<b^(1/8), the configuration requires
ρ≥1/(2n), and (1) costs at most √(2n) for its point categories.
The expected cost is O(n^(3/2)/√b) by (2).

For n≥b^(1/8) set τ₀=b^(1/32)/n and τ₁=n^(−11/20), with
τ₀<τ₁ for large b. Treat lines as follows.

* Below τ₀, use the singleton point categories. For each compatible
  point the singleton bin contributes mass >1/(2n). Thus the
  expected squared pair norm is ≤2n times the event probability,
  which by (3) costs O(n τ₀ log(b)/b) after this multiplication.
* Between τ₀ and τ₁ split into dyadic intervals [τ,2τ) clipped
  to the range. The same squared cost is bounded by a constant
  times n τ³ times the line count from (5), since three distinct
  points determine their line. This gives

      O(1/(nτ) + ρ + log(n+1)/n + n τ²).

  The expectation is polynomially small by the choices of cutoffs.
* Above τ₁ use separate factorizations per line. For mass between
  τ and 2τ, membership of three labels has cost O(τ^(3/2)).
  This also holds with distinctness imposed. Require the pair to
  be different, then subtract when the singleton matches either
  endpoint using point categories on that line. Summing with
  (5) costs

      O(1/(n² τ^(5/2)) + 1/(n τ^(3/2)) + √τ)

  per bin, where ρ≤1. The first two terms save powers of n.
  For nonempty bins τ≤ρ, so the last saves a power in expectation.

There are only polylogarithmically many bin choices. This proves
the claim. The equal-direction indicator E for three identical
nonzero points is easier. Use their point as singleton category,
requiring the pair to agree. The pair probability is at most ρ.
Both P and E therefore have negligible D, even with separable
polylogarithmically bounded weights.

## 5. Two simultaneous collinearities

The correction Q₂ can multiply configurations in different
arrangements on the same labels. The estimates of §4 alone cannot
be multiplied when they use different singleton roles. We show
for any two allowed line assignments, possibly at different targets,

    D(P P') = o(b).                                            (6)

This weaker threshold suffices because Q₂ has coefficient O(1/b).
The proof gives a power saving at this threshold. Use actual full
line masses for each assignment here. Split both into dyadic line
mass bins [τ,2τ) and [τ',2τ').

If either lower endpoint is below b^(−9/8), the independent-label
probability of the intersection is at most that for the lighter
configuration. By (3) its expectation is O(b^(−17/8) log b).
The individual-label cost √(N P_event) of §2 thus has expectation
O(b^(15/16) √log b).

For heavier bins we first record a factorization for **any**
singleton role. At mass [τ,2τ) the pair side has pointwise norm
O(1) and the singleton side O(τ^(−1/2)). Require distinct pair
points and use their line as the coordinate. The singleton lists
the lines in the bin through its point on which the point carries
at most half the line mass. There are ≤2/τ, since other points
on different such lines are disjoint. For the remaining dominant
point on a line use a point coordinate instead, with the pair
selecting the unique dominant point if present. Subtract equality
with either pair endpoint by point coordinates. The three tests
together give exactly P in the bin. Direct sums implement the
addition and subtraction with the stated bounds.

Use this factorization on the second arrangement. To choose the
common singleton, divide the first configuration into cases.

1. Some selected point has mass ≥τ/8. Take the first such role
   as singleton. For each pair its line lists at most 16 possible
   such points, so both norms can be bounded pointwise by constants.
   The earlier-role exclusions are one-label tests. Tensoring with
   the second representation costs O((τ')^(−1/2))=O(b^(9/16)).
2. All selected points have mass <τ/8. Use any singleton.
   The probability that two different points of mass <τ/8
   determine a line in this bin is O(log(b)/b) in expectation.
   Indeed at least 3τ/4 of the mass on that line is available for
   a different third point, with no restriction on its individual
   weight. Apply (3) on lines of mass <2τ. In the factorization
   above the first pair side vanishes off this pair event. Hence
   after tensoring, the expected cost is

       O((τ τ')^(−1/2) √(log(b)/b)) = O(b^(5/8) √log b).

Summing gives (6). The same estimate holds with either P replaced
by E or by the indicator of equality of a specified pair at a
nonzero point. These equality factors have pointwise bounded
representations across **every** cut, by using point coordinates
or just a scalar when the pair is on the same side. Thus one
may use §4's choice of cut for the other factor. In particular
two equality tests alone have bounded cost.

## 6. Consequences and the higher-dimensional obstruction

For one assignment of lines or zeros, write A_{ij} for equality
of two nonzero directions. Direct calculation gives

    L_{ij}=A_{ij},       K=P−E,       L=Σ A_{ij}+P−E.

A zero direction cancels from K, three equal directions contribute
−1, and three distinct directions contribute one precisely for a
collinear triple. For a target with arbitrary U_u take V_u=U_u
when dim U_u≤1 and zero otherwise. This gives the exact K contribution
of that target restricted to triples of dimension at most one
in each position. By §4 this part can always be removed from the
terms linear in K in Z. The other target is unrestricted there.

Now put the six dimension tests together. They are products of
one-label indicators given the environment. On their intersection
L and L_{ij} are sums of the displayed expressions over targets.
Expanding Q₂ gives products of two factors covered by §5. It
follows that

    D( Z 1{all six dimensions ≤1} ) = o_η(1).

This proves the advertised removal. In particular AF's necessary
and sufficient covariance test is unchanged on replacing Z by
Z times the indicator that at least one dimension exceeds one.
Indeed the square root of the scaled covariance is precisely D.

More generally, fix a bounded number of assignments per target,
each V_{u,h} a line or zero inside U_u, measurable before testing
labels. Suppose for that target the global spans Σ_u V_{u,h}
are in direct sum across h. Restrict each label to where
U_u=⊕_h V_{u,h}. Then the losses add across assignments on
these labels. The same expansion proves removal on this product
of tests for the two targets, including arbitrary further one-label
restrictions. A bounded union follows by inclusion-exclusion,
using one valid decomposition on each intersection. Assignments
may depend on B,t,w. A different choice of basis for every tested
triple would invalidate the factorizations.

The unresolved configurations include subspaces whose relations
mix directions across such decompositions. For example, three distinct
planes containing the same line in three dimensions cannot all be
coordinate planes of a common basis.
The Fourier
criterion (1) remains valid in every dimension, but the projective
line counts used above do not supply a bound for a general
subspace meeting the sum of two others. We have not bounded
the entire third component or established concentration.

## 7. Native checks

Run `sh replay.sh` with C++17 and UBSan. [check.cpp](check.cpp)
uses a weighted rational grid with repeated directions on 101
labels, counts every affine triple, and checks the signed rank
formula and the line representation with separate dominant points.
It verifies the integer form of (1) for the common-direction
kernel and tests the quadratic identity on two line arrangements.
[check.txt](check.txt) records both dominant and ordinary hits.
These deterministic checks test the finite reductions. They do
not measure the frequency of these sectors in random fibers.
