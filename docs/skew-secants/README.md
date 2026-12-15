# Skew witnesses concentrate in one ruling

We continue [CS #8220](https://github.com/isogeny-labs/crypto/pull/8220),
using [RW #8219](https://github.com/isogeny-labs/crypto/pull/8219)
and [RI #8216](https://github.com/isogeny-labs/crypto/pull/8216).
We study CS's remaining small-class contribution to the **linear**
primitive (2,1,1) test. Our reduction works throughout its extended
range n≤b^(4−80δ). Here b=N^(1/4) for N prime, and δ is any
fixed number in (0,1/100).

**Result.** Up to negligible centered affine error, the surviving
small witnesses can be required to belong to a single ruling of
a real doubly ruled quadric selected by the point pair. The secant
belongs to the opposite ruling. Moreover, on the retained plane
lists let w be the selected ruling mass and v the retained witness
mass before choosing the ruling. Then

    b^(1−10δ)/(4n) ≤ v/2 ≤ w,    v w² < b^(−3+9δ)/n.                  (1)

Thus a large-class reduction holds for n≤b^(3−17δ) for large N.
CS gave n≤b^(3−22δ) with the same thresholds. At larger n we
also eliminate all configurations above the product cutoff in (1),
with a further modification of the large term specified below.
We have not increased the limiting exponent 3 as δ decreases
to zero. The remaining interval is a limitation of the present
estimates. We have no lower bound on the signal.

## 1. Inputs and notation

Take a uniform base of k−3 letters in Z/N in the critical window
k ≍ √N of CS. For a target sum, use unordered triples with
repetition. For each possible new letter eliminate its column
from the new multiplicity rows using one pivot. The remaining
span modulo the old rows is its residual space, zero for an
old letter or no pivot. Use vector dimensions over the reals.
A plane A is two-dimensional and a point y is one-dimensional.
Each letter carries mass 1/N. Copies of a space form a type.
The environment comprises the base and the targets.

A hit (A,y,z) uses different points outside A whose secant
span(y,z) meets A in a point. Test labels u,v,(1−r)u+rv with
uniform distinct u,v and independent r uniform off 0,1. For
a statistic G write

    D(G)=√N ‖E[G | r]−E G‖₂.

Errors below are o(1) in D. The bounds save powers of b, so
polylogarithmic one-label weights, bounded environment factors
and the polylogarithmically many bins are allowed as in CS.
All masses in the proof use independent labels before imposing
the affine test. Three estimates from CS §1 will be useful.

* A type-dependent table bounded by one on an event of conditional
  mass p costs O(E√(np)) in D in a tested bin triple. Here each
  type mass is in (1/(2n_i),1/n_i] and n=min n_i. This follows
  from RI's Hilbert estimate using the heaviest bin as singleton.
* A representation as a scalar product of a pair vector and a
  singleton vector costs at most a constant times the expected
  product of their L² norms, for independent arguments.
* A measure on ordered dependent triples of distinct labels with
  all pair marginals ≤q/N² per label pair has expected total
  mass O(q log(b)/b) by RW (2). We use residual dimensions ≤2.
  Dependence means positive loss in dimension of the sum.

Use all types of mass ≤1/n as the auxiliary pool. A projected
class at A consists of outside points having one image direction
modulo A. It is small if its pool mass is less than h. Use CS's
parameters

    h=b^δ/n,    τ=b^(1−8δ)/n,    κ=b^(−2δ),
    ρ=b^(−1+3δ),    v₀=κτ=b^(1−10δ)/n.

Here are the precise outputs needed from CS §§3–5. The large
term has already been modified by removing selected meetings.
The residual small term lies over endpoint pairs y,z naming a
four-dimensional vector space H=H(y,z) containing y,z. In the
pool, after the CS filters each such pair has a set of small
witnesses in H of mass ≥v₀/2. Two independent draws from these
witnesses are skew (zero intersection) with probability
1−O(b^(−δ)). Indeed the unselected mass is at least κτ
and the valid name keeps a 1−O(b^(−δ)) fraction.
All small classes refer to the original pool. In particular
for fixed A,y the mass of admissible z is ≤h. These assertions
precede restriction to the tested plane bin.

We additionally trim point labels by CS §2 with threshold ρ
on four-flats. This loses expected mass O(1/(ρ b)), hence
squared cost O(nh/(ρ b))=O(b^(−2δ)) for small hits. Discard
the affected point pairs from the small term, keeping the
previous names for the others. Each H now has point mass ≤ρ.

## 2. A short list of planes in each four-flat

For each possible name H we construct a list B_H of planes of
total mass at most C t, where

    t=b^(−2+6δ).

With negligible error, for each retained endpoint pair at least
half its CS witness mass is on that list. The lists are chosen
before testing the plane label. This is stronger than bounding
the mass of each individual plane.

### Marking skew pairs

Form a graph on plane types by the following packing. Give each
unordered pair of distinct types A,B capacity μ_A μ_B where μ is
type mass. On every triple of pairwise skew types in a common
four-flat, pack as much mass as the remaining capacities allow,
charging it to all three pairs. Stop when no positive addition
is possible, marking the saturated pairs. Thus every such triple
contains a marked pair. The expected sum of marked capacities
is O(log(b)/b): it is at most three times the packed mass, and
distributing each packed triple uniformly over its label copies
gives pair marginals ≤1/N². The triples are dependent as six
dimensions map into four. All choices here and below can use
fixed deterministic tie breaking.

For a plane A inside H remove it locally if the mass of marked
skew neighbors in H exceeds t. A skew pair determines its H
uniquely. Thus the expected sum of locally removed masses over
all names is O(log(b)/(bt)). The associated small-hit mass
is bounded by this sum times ρh, since the first endpoint is
in H and the other belongs to a small class. It costs
O(nρh log(b)/(bt))=O(b^(−2δ) log b) in squared norm bound.
Discard entire endpoint pairs losing over one quarter of their
witness mass to these local removals, at most quadrupling the
mass estimate. For other pairs discard the removed witnesses.
The remaining draws are still skew with probability 1−O(b^(−δ)).

### Covering the locally remaining planes

Inside H use projective language, so the planes are lines in
projective three-space. A star consists of lines through one
point. A planar family consists of lines in one projective
plane. Both are pairwise intersecting. Each individual line
has mass ≤1/n=o(t), using the CS range n>b^(3−22δ) left
after its coarse reduction. The locally remaining lines have
marked degree ≤t by mass. There is no triple of pairwise
skew lines with all three pairs unmarked.

We show that outside at most four stars or planar families the
remaining mass is O(t). Here are details and constants.

1. While a star or planar family has mass ≥10000t, choose one.
   If it is a planar family with no point carrying ≥1/100 of
   its mass within the family, take that family as a sample
   block and remove the full family. Each outside line meets
   at most 1/100 of the block mass, by its intersection with
   the plane. For a star use the dual construction, testing
   planes through its center.
2. Otherwise a pencil (lines through a point in one plane) has
   mass ≥100t. Use that pencil as the block and remove both
   its star and planar family. An outside line meets at most
   one line of the pencil, of mass ≤1/n.
3. Three blocks are impossible. Draw one line independently
   from each, proportionally to mass. Conditional on a later
   line, the chance an earlier line meets it or is a marked
   neighbor is at most 1/100 + t/(100t) for large N. The
   union bound produces a forbidden triple.

After at most two blocks no star or planar family of mass ≥10000t
remains. If the residual mass M exceeds a sufficiently large
constant times t, draw six independent lines there. A given
pair coincides or is marked with probability at most (1/n+t)/M.
A given triple is distinct and pairwise intersecting with
probability ≤20000t/M. Indeed two distinct intersecting lines
force the third into their plane or their star. By a union
bound one can avoid all these events. Among six lines there
must be three pairwise intersecting or three pairwise skew by
the elementary Ramsey bound R(3,3)=6. This contradiction proves
the mass bound.

Take the residual family as B_H. On each retained endpoint
pair the deleted stars and planar families cost only O(b^(−δ/2))
of the normalized witness mass, since two draws in any one
of them cannot be skew. This fraction alone need not suffice
for our norm. In fact the CS proof gives a stronger estimate
before the worst-case κ substitution. Write r₀≥κ for the
unselected fraction at the pair and γ=b^(−5δ). The conditional
non-skew probability is O(γ/r₀²) by CS §5, also after losing
at most a fixed fraction. Thus the removed fraction relative
to the original small witnesses is O(√γ). Its squared cost is
O(nh √γ)=o(1) with a power saving. This proves the list assertion.
The mass v of retained witnesses is ≥v₀/2 for large N using
the 1−o(1) retention at the CS naming step and the quarter
threshold above. We continue with these lists.

## 3. What a third witness determines

Let A,B be skew in H. In coordinates H=A⊕B a common transversal
is the projective line spanned by (a,0),(0,b') for directions
[a] in A and [b'] in B. A third plane C skew to both is the
graph of an invertible linear map M:A→B. The transversal meets
C exactly when [b']=[Ma]. These coordinates concern incidence,
with the original outside-endpoint tests imposed separately.

Two such maps have the same projectivity if and only if they
are nonzero scalar multiples. Otherwise their graphs of
projectivities agree on at most two input directions, by the
eigenlines of one inverse times the other. Thus four pairwise
skew witnesses have at most two common transversals unless
they lie in one ruling

    R(A,B,C) = {A,B} ∪ {graph(λM): λ real, λ≠0}.

To see that this family is intrinsic, identify B with A by M.
The union is the set of projective pairs (x,y) of proportional
two-vectors, the quadric det(x,y)=0. Its opposite lines are
the transversals indexed by [a]. An invertible two-by-two
change on the pair of vectors acts by projectivities on the
scalar parameter and preserves the family and its opposite
lines. It can send any three distinct parameters to 0,∞,1.
Hence every three members recover the same ruling, and a
pairwise skew triple defines it uniquely. In particular there
is no general bound of two in the scalar case.

## 4. Suppressing four witnesses without a common ruling

Draw four independent retained witnesses at an endpoint pair.
Call the tuple bad if pairwise skew but not in one ruling.
The following bound includes the endpoint-pair mass and the
weight of its witness set:

    E_env E_{y,z} v Pr(bad | y,z) ≤ C h² t² log(b)/(b v₀³).    (2)

Use zero weight on ineligible pairs. To prove it, give ordered
plane quadruples in each B_H their product masses, restricting
to pairwise skew bad tuples. Their expected total over H is
O(t² log(b)/b). Indeed for triples of pairwise skew members of
the lists, the sum of product masses is O(t log(b)/b) in
expectation by the rank estimate in §1. A fixed skew pair
determines H so its completion mass is ≤C t. Then sum the
fourth member at cost ≤C t. This extra use of the rank bound
on triples saves a factor over simply counting skew pairs.

For a fixed bad tuple the endpoint secant is one of at most
two lines. Each such line supports at most h mass of possible
endpoints since all its points outside A project to the same
direction modulo A and it must give a small hit there. Thus
its pair mass is ≤h². Finally conditional sampling of four
witnesses and the leading v introduce v^(−3)≤8/v₀³. This proves
(2) without assuming independence between endpoints and lists.
After multiplying by n, the right side is

    O(n² b^(−8+44δ) log b),

a power saving throughout n≤b^(4−80δ).

For each pair, score each ruling by its mass fraction among
the retained witnesses and choose a largest one R(y,z) from
pairwise skew triples in that set. Use the empty set if none
exists. Its missing fraction is bounded by the chance of a bad
tuple plus six times the non-skew probability for a pair of
draws. In fact four good, pairwise skew draws force the fourth
into the ruling of the first three, so their probability is at
most the largest fraction. The non-skew error after weighting
by v costs O(nh γ/κ) in squared norm bound as in CS. Together
with (2) this permits dropping all witnesses outside the chosen
ruling. Discard entire pairs losing over half, at most doubling
the lost mass bound. On remaining pairs the ruling carries at
least v₀/4. The secant belongs to its opposite ruling because
it meets the generating triple.

## 5. Removing the heaviest rulings

For each H and ruling R write w_R for its mass in B_H. Only
rulings determined by triples need be considered. Three independent
draws in a ruling with w_R≥v₀/4 have distinct types with probability
at least 1/2 since individual masses are ≤1/n. They are skew
and determine R uniquely. Consequently

    E Σ_{H,R : w_R≥v₀/4} w_R³ = O(t log(b)/b)                   (3)

by the triple count from §4.

Bin the retained witness mass v and selected ruling mass w
dyadically with lower endpoints V and W. Use a pair vector
giving the unit coordinate (H,R) on endpoint pairs in this
bin where v w²≥b^(−3+9δ)/n. The plane vector lists every such
(H,R) where the plane lies in B_H and belongs to R. The expected
squared plane norm is O(t log(b)/(b W²)) by (3). The squared
pair norm is at most h/V by total small-class mass. Thus the
squared cost is

    O(h t log(b)/(b V W²)) = O(b^(−2δ) log b).

Here V W²≥b^(−3+9δ)/(8n) for any nonempty bin. The list
coordinate includes H even when the same plane occurs in more
than one list. All tested bin restrictions are one-label masks.

### Accounting for the extra incidences

The factorization subtracts **all** listed incidences in those
bins. We check the difference from the retained small term.

* Every member of the ruling meets the endpoint secant. The
  intersection points are distinct for different members.
  At most two types contain an endpoint, and at most 1/γ types
  meet at a direction already selected by CS §4. Their total
  error in squared cost is O(n (h/v₀)(2+1/γ)/n)=o(1), using
  the pair-mass bound and the heaviest-bin estimate.
* A remaining small hit through this list entry is a CS pool
  witness. If it fails the valid-name requirement its mass is
  covered by the original discarded mass bound of CS §5,
  O(h γ/κ). All other local plane exclusions are already encoded
  in B_H, and the point trimming and endpoint filters are
  encoded by the pair. Thus newly subtracted small hits outside
  the retained set are negligible. This argument uses the
  mass bound, so it remains valid on a subset of those errors.
* Any extra **large** hit is removed from the CS large term.
  Use that term before the optional large-class restriction
  in CS §5. Endpoint and plane masks for the new incidence
  guarantee that this is an untrimmed hit, and we have already
  accounted for overlaps with the CS list of selected directions.
  Equivalently retain just the large hits surviving both
  subtractions. One may then apply the large-class restriction
  using its original mass estimate.

This proves (1) with the stated modification. Independently
v≤C t by §2, so v≥v₀/2 alone forces n≥c' b^(3−16δ) for an
absolute c'>0. This gives the asserted range n≤b^(3−17δ).
For larger n the product test constrains how many different
members of the same ruling can occur in B_H even when only a
small fraction contribute at the tested pair. For example,
v≤2w gives v≤4^(1/3) b^(−1+3δ) n^(−1/3) on the residual test.

## 6. Barrier and checks

In a four-flat take A,B the coordinate planes and the graphs
of arbitrarily many distinct nonzero scalar multiples of the
identity. Every pair is skew. Every transversal indexed by
([x],[x]) meets every plane, at distinct points. On each of
arbitrarily many such transversals choose two fresh endpoints
away from those meetings. This realizes complete incidence
with diffuse meeting probabilities and no two-agreement bound.
It is a geometric barrier only. It need not model residual
spaces of a random triple sample. A full proof of vanishing
still needs control of the surviving ruling incidences, the
filtered large term and the scales beyond the CS extended range.
The quadratic correction in AF #8215 is separate.

Run `sh replay.sh` with C++17 and UBSan. [check.cpp](check.cpp)
uses integer matrices and primitive projective representatives.
It enumerates all invertible two-by-two matrices with entries
from −2 through 2, compares every pair on 72 directions, checks
changes of frame within scalar families, and verifies a complete
incidence example with 100 graphs. [check.txt](check.txt)
reports zero, one and two agreements for different projectivities
and full agreement for proportional matrices. The finite checks
do not estimate asymptotic witness masses.
