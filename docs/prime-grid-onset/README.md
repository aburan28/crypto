# Prime-order triple gaps above cube-root density

Let N tend through primes. Choose a uniform k-subset of the group
of order N. Group all unordered triples with repetition by sum.
A profile counts triples on three, two and one distinct letters
(ABCs, doubles and constants). Let X count unordered pairs of
equal-profile fibers with different rational ranks of their
multiplicity rows. Following
[#8206](https://github.com/isogeny-labs/crypto/pull/8206) assume

    N^(1/3) = o(k),     k = o(√N).
    μ = binom(k,3)/N,   δ = k²/N,   γ = (k)_9/(72 N⁴),   H=N/√μ.

Subscripts in parentheses denote falling factorials. Write φ
for the standard normal density. A grid is an array of nine
distinct indices in which all three row sums and all three
column sums agree. Ignore permutations of the rows and columns
and transposition. Let G count grids.

## Results

**The hit threshold is k of order N^(4/9).** Throughout the range,

    Pr(X>0) ~ 1−exp(−γ),    E X ~ γ H/(2√π).

The law of G has vanishing total variation distance from
Poisson(γ), with error o(γ) when γ→0. The following size
limits give more information than the probability alone.

* For γ→0, given X>0, X/H converges in law to φ(Z) for
  Z standard normal.
* For k ~ c N^(4/9), X/H converges in law to the sum of
  P independent copies of φ(Z), with P independent Poisson
  of mean c⁹/72. Given a hit take the same sum given P>0.
* For γ→∞, X/(γH) converges in L¹ to 1/(2√π).

A grid forces a dependence by summing rows versus columns.
Its degree, the number of ABCs at its target, is typically
μ+√μ Z to first order on the fluctuation scale. It matches
about H φ(Z) full-rank fibers. The proof has to allow
intersecting triples, even at a single fixed target. Their
expected pair count is of order k⁵/N² and can diverge.

## Local degree estimates

Write D_t for the ABC degree. Fix r different targets.
Allow up to C log N positions to be fixed at arbitrary
distinct values. Complete by a uniform ordered sample without
replacement. In this section remove the deterministic counts
of all-fixed triples from D_t, calling the remaining degrees F_t.

Uniformly over the targets, fixed positions and integer vectors d,

    μ^(r/2) Pr(F=d) = ∏_i φ((d_i−μ)/√μ) + o(1).                  (1)

We also use the corresponding result for differences F_i−F_0
at r+1 distinct targets. The limiting density is that of
(Z_i−Z_0) for independent standard normals, centered at zero,
with the same factor μ^(r/2). In particular equality between
two full degrees costs O(1/√μ) even with arbitrary deterministic
shifts. Our proof gives both results by Fourier inversion.

### Connected moments and the ordinary central limit

First use iid uniform letters at all free positions. Collisions
or hitting any of the fixed letters cost O(δ+k log N/N)=o(1).
Thus weak limits transfer directly. Free ABC indicators are
joined when their index sets meet. Disjoint collections are
independent. For any fixed order j, the sum over connected
ordered j-tuples of joint occurrence probabilities is O_j(μ),
with constants also allowed to depend on r and C. Indeed there
are O(k³/N) initial expected occurrences. Reorder a connected
tuple to attach each subsequent triple at an old site. When
it introduces a new site, solve at a fresh unit pivot at total
cost O_j(k²/N). With only old sites there are boundedly many
choices and we may drop the test.

The same bound holds for a product of joint probabilities
on any partition of the tuple. Use independent copies of
the letters for different parts. A globally fresh index is
still fresh within its part. Equivalently, reveal the formula
in connected order and drop tests without globally fresh
sites. These bounds include repeated indicators. The elementary
joint cumulant formula is a fixed linear combination of these
products. Cumulants vanish on disconnected tuples by
independence, so all fixed-order cumulants of any fixed linear
combination of degrees on free sites are O_j(μ).
Different index triples have independent sums by private
pivots. Same-triple indicators for different targets are
exclusive. Thus the covariance matrix divided by μ tends to
the identity. Cumulants of order at least three vanish after
normalization, proving the normal limit by moments.
Mixed triples have expectation O(k² log N/N+k log² N/N),
which is o(√μ) since √μ log N/k tends to zero. Removing
O(log N) positions changes the mean by the same order.
This proves the joint central limit for (F−μ)/√μ.

### Lattice smoothing from random choices

For every free index prepare two candidate letters and select
one by an independent fair bit. Sample the entire candidate
list without replacement off the fixed values. The selected
sample has exactly the desired law. For estimates on bad
candidate lists we can first use iid candidates and divide
by the probability of distinctness and avoidance, tending to
one. This conditioning is on the list alone, leaving the bits
independent.

An event specifies a free index triple, one option per site,
and one prescribed target, and asks whether these three
candidate letters hit it. Join events by common **indices**,
regardless of the specified options. For each target there
are (8+o(1))μ events in expectation. Count unordered pairs
of different realized events sharing an index across all
targets. The expected count is O_r(k⁵/N²)=o(μ). Indeed
distinct candidate triples have private pivots, even if
they use the same three indices with different choices.
Identical candidate triples cannot hit two different targets.

Also record potential mixed arrivals. Use one indicator per
choice of one or two free indices and their options, asking
whether any completion by fixed sites hits any requested
target. Its allowed sum set has size O_r(log² N) or
O_r(log N) respectively. Their expected total is
O_r(k log² N/N+k² log N/N)=o(μ).

For each of the event counts, the conflict pair count and
the mixed count, the centered moment of order 2j is O_j(μ^j).
Here are details for the tail strength needed in inversion.
Treat one conflict as a variable which is the product of
its two constituent indicators. Join variables by shared
indices. For a connected tuple of conflicts the underlying
list of individual events is connected, including the two
within each conflict. The same connected sum bound as above
applies to each product of moments, keeping both constituents
in the same copy. The extra choices of bits and of grouping
the bounded list into pairs cost only a constant. For mixed
events use the union tests just defined. The initial sum is
O(μ) and a touching test with a fresh site costs at most
O_j(k log N/N), while an old-only test has bounded choices.
Thus all cumulants of orders 2 through 2j are O_j(μ).
In the centered moment expansion every partition block has
size at least two. This proves the bound.

It follows by Markov that, except with probability O_j(μ^(−j)),
each target has at least μ realized events isolated from all
other events and from all mixed tests. Indeed discard both
ends of every conflict. Each realized mixed test then touches
at most two of the remaining disjoint events. For example
one may require at least 6μ events per target, at most μ
conflicts and at most μ mixed tests. These conclusions
transfer to the without-replacement list with the same order
of error, without adding an O(δ) exceptional probability.

Conditional on this good list, each isolated event contributes
an independent Bernoulli(1/8) to its coordinate. No other
possible arrival uses its bits. The modulus of the joint
characteristic function of F is therefore at most

    exp(−c₀ μ Σ_i sin²(t_i/2)) + O_j(μ^(−j)),

after averaging the lists, for an absolute c₀>0. For the
difference vector substitute the frequencies t_1,...,t_r
and −Σ t_i, dropping the last sine term. On [−π,π]^r
scale frequencies by 1/√μ and take j>r/2. The first term
is dominated on the expanding domain by an integrable
Gaussian, and the integral of the error tends to zero.
The central limit gives pointwise convergence of centered
characteristic functions. Fourier inversion now gives (1)
and the difference version with uniform additive errors.
All estimates hold for arbitrary sequences of distinct
targets and fixed values, so the conclusions are uniform.

### Partners at a planted target

Now fix only boundedly many letters and a target t. Put

    Z_t=(D_t−μ)/√μ,    A_t = #{w≠t : D_w=D_t}.

Under this planting,

    A_t/H − φ(Z_t) → 0 in L¹,     E[(A_t/H)²]=O(1).             (2)

Indeed condition on D_t=d in a bounded standardized window.
The bounded deterministic shifts in (1) are negligible there.
For one or two specified other targets the conditional matching
probabilities are uniformly asymptotic to (φ(Z_t)/√μ)^j
for j=1,2. This gives conditional concentration by the first
two factorial moments. The unconditional second moment bound
follows from the one- and two-difference local bounds, and
the central limit controls tails by Cauchy–Schwarz.

The expected number of these partners containing a repeat
(double or constant) is o(H). Sum over O(k²) possible repeat
rows, fixing their at most two additional letters before
testing degree equality at the resulting target. If it equals
t it is excluded, and otherwise (1) for differences gives
O(1/√μ). The bound is O(k²/√μ)=o(H). This step also works
when k² itself exceeds H.

## Counting dependent fibers

For an upper bound start with iid uniform letters indexed by
the k positions. Conditioning on distinctness multiplies
nonnegative witness estimates by at most 1+O(δ). Retain
cancellation in the patterns: two different triples of one
fiber share at most one occurrence on a distinct sample.

Let B be the number of dependent fibers. We construct a
collection of nongrid witnesses of expected size o(γ) such
that every dependent fiber is a grid target or has a witness.
Each witness fixes its target using O(log N) positions.

Take a minimal rational dependence in the fiber. Its rows
are connected by intersections and each position occurs in
at least two rows. Repeats have distinct centers and are
independent by strict diagonal dominance, so an ABC occurs.
Choose an affine basis of the circuit rows modulo N, of
size b. Start with a repeat if present, otherwise any row.
Grow by touching rows with fresh positions until the support
is covered, then finish the basis. A fresh coordinate ensures
independence. Every basis row has at most one private position,
since two would appear together in every row using either
one, contradicting cancellation on their second occurrence.

Consequently the support size s satisfies s≤2b−1. With a
repeat the incidence count gives 2s≤(3b−1)+b. Without
repeats equality at 2b would force one private site per row
and a connected cycle of shared pairs on the basis rows.
Here b≥4 since a linearly intersecting triple system on
at most six sites has at most four rows and an all-ABC
dependence needs at least six (each sign must cover three
sites of an opposite row). On a cycle of length at least
four, two nonzero coefficients of an affine combination
leave two private entries and at least two cut entries.
Three leave three private entries and a nonempty cut, and
four already give too many. Thus no extension is possible,
contradicting dependence. An integer primitive relation survives
modulo N and has coefficient sum zero, so an extension is
indeed required.

### Small supports

For any fixed pattern and sufficiently large prime N, affine
rank is its rational affine rank. With r=b−1 the probability
of the equalities is N^(−r). We recall the bounded-support
tests from [#8201](https://github.com/isogeny-labs/crypto/pull/8201),
[#8204](https://github.com/isogeny-labs/crypto/pull/8204)
and [#8206](https://github.com/isogeny-labs/crypto/pull/8206).
Only the combinatorial rank statements are used, independently
of their density hypotheses.

| Sites | Minimum r or exception | Cost relative to γ |
|---|---|---|
| ≤4 | impossible | 0 |
| 5,6 | 3 | O(N/k³) |
| 7,8 | 4 | O(1/k) |
| 9 outside the grid | 5 | O(1/N) |

For the first line an ABC on three positions needs a seed
if there is no fourth site. On four sites there is only one
ABC. Three balancing repeats would all be constants on its
sites. With four repeats the four-site classification forces
a seed, a good block or a cyclic four-set. These require
nontrivial 3- or 2-torsion. At five sites the odd-rank
lemma of #8201 applies. At six the private-site bound suffices.
At seven, all-ABC dependence is impossible by the seven-site
Gram matrix lemma of [#8196](https://github.com/isogeny-labs/crypto/pull/8196),
and #8204 gives rank at least four with repeats. At eight use
the support bound. At nine the odd-prime certificate of #8206
leaves just the grid at rank four. The ratios tend to zero
throughout our range.

### Long circuits and the cost of a connected basis

The number of patterns cannot be absorbed into a fixed
constant when δ tends to zero slowly. For b≤L=⌈log N⌉
count connected unordered independent lists of b rows by
a rooted plane spanning tree of the intersection graph.
There are at most 4^b shapes. Give each row three ordered
slots, with repetitions allowed. For every tree edge choose
one slot in each endpoint to identify, at most 9 choices.
In tree order the remaining 2b+1 slots are unrestricted.
Every connected list has such an encoding. To use s distinct
positions put e=2b+1−s. Choose the e slots repeating
previous names, identify each to a previous position and
give new positions at most k choices. This gives at most

    C₁^b (3b)^e k^(2b+1−e)

lists for an absolute C₁, including the choice of repeated
slots. Count only affine independent lists, at cost N^(1−b)
per list. For full bases e≥2, so summing over e costs at
most C₂^b b² k^(2b−1) N^(1−b). Since b≥6 when s≥10,
their total relative to γ is bounded by

    C₃ Σ_{b≥6} b² C₂^b δ^(b−5) = O(δ).

For a basis larger than L just keep a connected independent
prefix of length L. Dropping the e restriction costs at most
C₄^L k³ δ^(L−1), smaller than any inverse polynomial since
δ→0. Thus the expected number W of nongrid witnesses is
o(γ), using the small pattern list, the connected bases
and the prefixes. In particular E B ≤ E G + E W.

On each planted witness the fixed positions include all its
rows. After exposing their values the remaining letters are
a uniform completion. Thus (1) for differences bounds the
expected number of same-degree partners by O(H), uniformly
even on a long prefix. All gaps whose lower-rank fiber has
no grid contribute o(γH) in expectation. This avoids a loss
of √μ from bounding every such partner count by N.

## Grid process

There are (k)_9/72 placements. For fixed indices choose
the common target and four upper-left values freely, then
complete the array by the sums. This costs N^(−4). Under
planting, all old values are distinct except with probability
O(1/N) by the primitive cell differences of #8206. Hence
E G ~ γ also after conditioning the sample to be distinct.

### Overlaps

Given a planted grid, the cost for a second grid using f
fresh positions, 1≤f≤8, is O(k^f/N^r_f), where r_f is
the minimum rank of its five line differences on those
columns. The native minor check below gives the lower bounds

| f | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---|---|---|---|---|---|---|---|
| r_f | 1 | 2 | 2 | 3 | 3 | 4 | 4 | 4 |

All costs are o(1). For f=0 a different arrangement costs
O(1/N) by the integer check of 5039 systems in #8206.
These estimates hold in the iid model. Thus the expected
number of intersecting distinct pairs is o(γ), and

    E G² = O(γ+γ²).

For the grid count use the local dependency graph joining
placements with common indices in the iid model. The sum
of products of their marginal probabilities, including
diagonal terms, is O(γ k⁸/N⁴)=o(γ). Joint probabilities
off the diagonal sum to o(γ) as above. The scalar
Chen–Stein dependency-neighborhood bound with factor
min(1,1/γ) gives Poisson(γ) in total variation up to
o(min(1,γ)). Conditioning on distinctness costs O(δ)
in total variation, enough unless γ→0. In that case
E G ~ γ and E (G)_2=o(γ) on the subset model give the
relative claim directly.

### Degrees carried by grids

For bounded γ→λ>0, the grid count with marks Z_t converges
to a Poisson number of independent standard normal marks.
Here are details to control higher overlaps. Disjoint ordered
j-tuples of placements have intensity asymptotic to γ^j.
Under planting their targets are independent uniform before
conditioning on distinct letters and are different except
with probability O_j(1/N). Their old values are distinct
with probability 1−O_j(1/N). The joint degree central limit
above applies after fixing those values, since the old counts
shift degrees by O_j(1). Thus disjoint factorial moments for
marks in continuity intervals have the product limits.

At the first unintended overlap, the fresh-position bounds
are unchanged against any bounded exposed union. If a new
grid is wholly on a union of disjoint planted grids it is
either an alternative arrangement on one, or imposes a new
equation across them. Indeed a nonzero restriction of a
line difference to one planted grid can vanish identically
only if its support has size at least four. The difference
space there consists of matrices a_i+b_j with Σa_i+Σb_j=0,
and its minimum nonzero support is four: two different rows
differ everywhere, so support at most three would force
a zero row and then a single constant line. Identical rows
give the column alternative. Either single line violates the
sum constraint. A difference of two disjoint new rows has
six sites and cannot split into two such supports. Hence
if all differences were identities, all three new rows
would lie on the same old grid. The remaining case therefore
costs O_j(1/N). Subsequent extensions have bounded conditional
sum by the same partial-column ranks, O(1) wholly old choices
and γ=O(1) for disjoint additions. This proves the marked
factorial moment assertion. Independent Poisson laws on finite
interval partitions are moment determinate. Tightness of
the marks follows from the one-grid central limit.

For γ→∞ only first and second moments are needed. For
γ→0 a single planted mark has the normal limit, and the
probability of two grids is o(γ). Conditioning on distinct
letters in these fixed-plant calculations changes intensities
and bounded mark averages by relative or additive o(1),
respectively.

## From grids to actual gaps

Let U be the sum of φ(Z_t) over grid placements that occur.
We prove the quantitative reduction

    E |X/H − U| = o(γ).                                         (3)

By (2) summing A_t/H over grids instead of their marks
costs o(γ) in L¹. This sum counts every gap from a grid
target at least once. The other gaps have expected count
o(γH) by the witness argument. For the reverse bound we
discard the following comparisons.

* A grid target with any repeat. Under one planting a repeat
  on its nine letters costs O(1/N) by the old-line test
  of #8206. Other repeats cost O(k²/N) by fresh pivots.
  The second moment in (2) and Cauchy–Schwarz control all
  its discarded partners.
* A partner with any repeat. Its expected cost per grid
  is o(H) by the exposure argument after (2).
* Multiple grids at the same target. Intersecting pairs
  cost o(γ) in number. Disjoint pairs at equal targets
  cost O(γ²/N)=o(γ). Thus the probability of nonuniqueness
  under a random grid planting is o(1), and (2) again
  controls the cost of discarding all such roots.
* A dependent partner. On B≤εH the loss is at most εHG.
  For the complementary event, its probability under
  size bias by G is at most

      √(E G² · E B/(εH)) / E G = O(√((1+γ)/(εH))).

  This tends to zero for fixed ε since γ=O(√N) and
  H is at least of order N^(3/4). Under the same size bias
  and choosing one of the present grids uniformly, the
  second moment of A_t/H is bounded by (2). Thus this
  exceptional event also costs o(γH). Send ε to zero.

The retained comparisons are genuine gaps with a unique
orientation: the grid forces lower rank and the partner
has full rank at the same profile. No independence assumption
on additional rows at the grid target is needed. This
establishes (3).

For one grid the limiting mean mark is ∫φ²=1/(2√π).
It follows that E U ~ γ/(2√π). When γ diverges, disjoint
pairs have asymptotically independent marks, and intersecting
pairs contribute o(γ). Hence U/γ converges in L² to that
constant. For bounded positive limiting γ the marked
Poisson convergence gives the asserted sum by bounded
continuous approximation on mark intervals. Given just
one grid in the rare regime its mark converges to φ(Z).

For the hit event, X>0 with no grid costs o(γ) by the
witness count. In the rare regime (3) gives an error tending
to zero in probability after conditioning on a grid. Its
mark is positive almost surely in the limit, proving the
relative hit claim and the conditional law. At finite
positive limiting γ, joint convergence of G and X/H shows
that on G>0 the probability of a missed hit tends to zero,
by taking a positive cutoff down to zero. Above the window
the L¹ limit gives a hit with high probability. Together
these prove all results.

## Replay and limits

Run `sh replay.sh` with a C++17 compiler. The undefined-behavior
sanitizer build of [check.cpp](check.cpp) reproduces
[check.txt](check.txt). It checks all 511 nonempty restrictions
of the five grid differences modulo 101. A nonzero minor
there is a nonzero integer minor, hence still nonzero at all
sufficiently large primes since the list is fixed.

The separate simulation draws uniform subsets, computes
degrees at residues 0 and 1 by pair complements, and counts
pairs of arriving ABCs meeting at a letter at target zero.
The last column is the measured tie frequency times √(4πμ),
whose limit by (1) is one. At N=1000003 and k=500 there
are about 3.90 intersecting pairs per draw on average and
the ratio is 0.93967. These finite checks provide neither estimates
of a rate of convergence nor simulations of rare grid hits.

At k of order √N the active-triple neighborhoods are no
longer sparse in the sense δ→0. Repeats can affect a
positive fraction of profiles, and the connected-basis
series used here need not be negligible. The square-root
boundary and groups with small characteristic are outside
this theorem.
