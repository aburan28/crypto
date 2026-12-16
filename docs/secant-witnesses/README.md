# Repeated secants and the cost of eliminating a witness

This continues [SS #8218](https://github.com/isogeny-labs/crypto/pull/8218),
using [BD #8214](https://github.com/isogeny-labs/crypto/pull/8214)
and [RI #8216](https://github.com/isogeny-labs/crypto/pull/8216).
We study the linear primitive (2,1,1) term. Our inverse theorem
gives necessary conditions for a nonvanishing contribution. It
leaves open whether the remaining configurations occur often
enough to contribute.

## 1. Setting and results

Take N prime, b=N^(1/4), and a uniform base of k−3 labels in Z/N
in the critical window of SS, so k ≍ b². For a target sum take the
multiplicity rows of its unordered triples with repetition. At a
possible new label take just its new rows, eliminate its column
with a pivot, and take the span of the remaining rows modulo
the old row span. This is its residual space, zero if no pivot
exists or the label is old. Real ranks agree with rational ranks.
Work at one target. The base and targets form the environment.

Call a two-dimensional residual space A a plane and a
one-dimensional space y a point. A hit (A,y,z) has distinct
points outside A with secant span(y,z) meeting A in a point.
Equivalently the images of y,z modulo A have the same direction.
This is exactly the primitive test of SS. Labels carry mass 1/N
each. A type is an actual residual space, with mass the sum over
its copies. Space names in sums can represent labels with these
multiplicities.

The tested labels are u,u+s,u+rs with uniform u, uniform nonzero
s and independent uniform r outside 0,1. For a contribution G put

    D(G) = √N ‖E[G | r]−E G‖₂.

An event is removable here when its indicator times any allowed
weight has D=o(1). We allow bounded environment factors and
products of one-label weights bounded by fixed powers of log N,
also allowing polynomial size on a superpolynomially rare
exception. This includes the linear weights of SS at fixed smooth
cutoff. All three choices of plane position and both targets
can be summed. No conclusion about arbitrary further restrictions
or quadratic products is implicit in removability.

**Type cutoff.** For every fixed ε>0 we may discard hits where
any role has type mass ≥b^(−3/2+ε). More generally restriction
of a role to at most b^(3/2−ε) environment-selected types is
removable. The earlier light-completion test alone gave the
threshold b^(1−ε) for the bin parameter.

**Inverse theorem.** Fix 0<δ<1/10. Bin each of the three type
masses in (1/(2n_i),1/n_i] for powers of two n_i and set
n=min n_i. Up to removable terms we may impose n>b^(3/2−δ).
In each bin use the following enlarged pool for all auxiliary
counts. Take all plane and point types of mass ≤1/n. Put

    h=b^δ/n,      τ=b^(1−δ)/n,      γ=b^(−δ/4).

For A and a projected direction modulo A, let C be the class
of pool points outside A projecting to that direction. Its
mass is α. Every hit belongs to a unique such class at its plane.
The following tests can be imposed together up to an error
tending to zero in D.

1. **Large class, α≥h.** On drawing two points independently
   by mass from C, the probability of a distinct pair with
   at least τ mass of plane witnesses in the pool is at least
   1/3−γ.
2. **Small class, α<h.** The pair y,z has mass β≥τ of plane
   witnesses in small classes. Sample two witnesses independently
   from that fiber. Except with conditional probability at most
   γ+1/(nτ), their planes A,B are different and the following
   test holds for the way they meet the secant. Bin β in [d,2d)
   with dyadic d. In the same bin these planes share ordered
   point pairs of mass at least dτ, counting only small-class
   witnesses with the same meeting pattern (same point or
   different points). Consequently the mass of possible first
   endpoints of these shared pairs is at least dτ/h. For
   different meetings both endpoints are in A+B, of dimension
   at most four. For concurrent meetings all these secants pass
   through the fixed point A∩B.

In the second case the conditional assertion is about the whole
fiber. It does not require the originally tested A to be typical.
In particular small classes disappear altogether for
n<b^(2−3δ)/2. Up to a further removable error we may require
that for n≤b^(5/2−4δ) the conditional probability of different
meetings is at most γ+1/(nτ). Thus at those scales almost all
small-class witnesses meet the secant at one common point.
The order of the quantifiers matters since the tests use
enlarged pools even when a bin contains very few of their members.

## 2. A weighted pair bound

All probability calculations for the counts in the proof use
independent uniform labels, rather than the affine test triple.
For an event of independent probability p conditional on the
environment, determined by the three types in a bin, RI §2 gives

    D ≤ C E √(2n p)                                             (1)

before any polylogarithmic weight factors. Indeed take the role
with parameter n as singleton. In the Hilbert factorization use
its type as a unit coordinate. The other pair lists the compatible
types. Each such type contributes more than 1/(2n) of singleton
mass. For M possible singleton types without a mass lower bound,
use coordinates scaled by the inverse square root of the type
mass on the singleton side and by its square root on the pair
side. This gives C E √(M p). The same proofs apply to arbitrary
fixed-order nonnegative tables bounded by one on the bin, using
their entries in the pair vector and bounding squares by entries.

Here is the rank input, including its normalization. A nonnegative
measure on ordered tuples of j distinct labels, j fixed, may be
selected using the environment. Suppose every tuple has rank loss
at least one on the residual spaces, and every two-position
marginal has mass ≤q/N² at each ordered pair. Then

    E [total mass] ≤ C_j q log(b)/b.                            (2)

We use only spaces of dimension at most two, taking zero at other
labels. To prove (2), combine orders into unordered edges with
weights in units 1/N². Pair codegree in these units is at most
j(j−1)q. The BD §1 rank lemma applies to weighted codegrees by
replicating rational weights and scaling the penalty by the same
denominator. For real weights approximate from below and pass to
the limit in the final mass estimate.

In detail, maximize weighted edge losses on chosen subspaces
minus λ times total dimension D_λ. Their joint span has dimension
≤C_j q D_λ/λ. For λ between 2C_j q N/b and C'_j q N use
s=ceil(2C_j q N/λ) uniform labels. Sampling and BD (6) give
(s/N−C_j q/λ) E D_λ≤C s²/b, hence E D_λ≤C'_j q N²/(λ b).
Below this range use D_λ≤2N. Above it the maximum is zero by
the vertex degree bound, taking C'_j sufficiently large. Integrate
as in BD (7) and divide by N². This proves (2). Zero q is trivial.
The proof works for finitely many edge sizes by summation.

**Random normalization.** Let ρ be the maximum mass of nonzero
spaces meeting any fixed vector flat of dimension at most four
nontrivially, maximizing over flats after seeing the environment.
Then Eρ=O(b^(−1/2)). Choose one direction in the intersection
for each contributing space. On a uniform s-set their expected
loss conditionally is at least sρ−4. Use BD (6) at s=floor(√b).

Any fixed two roles in a hit have completion mass at most ρ.
For two points the plane meets their secant. For a plane and
point, the second point lies in their span. Thus for any
environment-selected subset of hits of mass p, apply (2) to
its uniform-label measure **divided by ρ**, taking zero when
ρ=0. This gives

    E[p/ρ] ≤ C log(b)/b,     E √p ≤ C b^(−3/4) √log b.          (3)

The second estimate is Cauchy–Schwarz. The normalization precedes
the expectation, so no independence between ρ and p is needed.
Together with (1) this proves the type cutoff and the initial
bin restriction, summing at most O(log³ N) bins. For a mass
threshold cutting through a bin one may restrict to that
subset of types or lose a factor two in the bin parameter.

## 3. Replacing a plane by four point witnesses

Fix a bin and use its pool throughout. For a large class C,
form the graph on its labels joining distinct directions whose
pair has plane completion mass <τ in the pool. Coincident
directions have probability at most 1/(nα)≤b^(−δ) for two
independent draws. If test 1 fails, the edge probability is
therefore ≥2/3+γ/2 for large b.

Four independent draws form a clique with probability ≥c γ³.
For clarity, sample l=ceil(12/γ) positions independently and
put the graph on those positions with the inherited edges.
Its expected edge count exceeds l²/3 by Ω(γ l²).
Deleting one edge per four-clique suffices to leave a graph
with at most l²/3 edges by Turán's theorem. Dividing the resulting
expected clique lower bound by binom(l,4) proves the assertion.

Put weight α² times the plane label mass on each failing class,
draw four points in it with replacement, and keep only cliques.
The resulting four-label measure is supported on dependent tuples:
all points are in the three-dimensional preimage of one direction
modulo A. For any two specified positions, the two factors of
1/α cancel α². The plane labels for which both fixed points
qualify have mass <τ, because distinct directions in one class
give a primitive hit. Thus each pair marginal is bounded by τ/N².
By (2),

    E Σ_{failing classes} (plane mass) α² ≤ C γ^(−3) τ log(b)/b.

This bounds the mass of tested hits lost in the large case,
including when the tested point bins are different. By (1)
the squared cost is O(n γ^(−3) τ log(b)/b)
=O(b^(−δ/4) log b), before polylogarithmic factors. This proves
test 1. The constant 1/3 comes from forbidding four-cliques in
the light-pair graph. We do not assert that it is optimal for
the geometric problem.

## 4. Replacing a repeated point pair by two planes

On small classes let W(y,z) be the pool of plane labels giving
a primitive hit on the ordered point pair and having class mass
<h there. Write β=|W|/N. All these counts use the fixed bin's
pool. The hits with β<τ have mass O(τ log(b)/b) in expectation
by (2) on triples. Indeed the plane-point completion masses are
≤h and h≤τ. They are removable by (1).

For β≥τ, sample two labels A,B independently and uniformly from
W(y,z). For fixed y,z the chance of identical plane types is
≤1/(nβ), including literal label coincidences. For distinct planes
write σ for the pattern of meetings. There are two possibilities.

* At a common meeting point the two planes have a one-dimensional
  intersection. Every shared secant with that pattern passes
  through this same point.
* At different points, two different directions span the secant,
  so y,z lie in A+B. If A,B are disjoint as vector subspaces,
  a fixed y outside both determines at most one such secant.
  Indeed in the direct sum decompose its representative as
  a+b. The two meeting directions have to be those of a and b.

Both cases give positive loss on the triple A,B,y after deleting
z. The first uses a pair dependence and the second uses membership
in the sum. The same holds interchanging y,z.

For each dyadic β bin [d,2d), d≥τ/2, and pattern σ define

    λ(A,B) = E_{y,z} 1{β in bin, β≥τ, A,B∈W(y,z),
                        distinct plane types, pattern σ} / β,

where division is inside the average and the summand is zero
off its support. Point labels here have ambient uniform mass 1/N,
with invalid labels contributing zero. The variable λ measures
how much mass is transferred to the ordered pair A,B.

Start with the ambient ordered point-pair measure, weight it by
β, sample the two witnesses, and restrict to this bin and pattern
and to λ(A,B)<τ. Push forward to (A,B,y). At a specified A,B the
mass is at most λ(A,B)/N² after restriction to light pairs, hence
at most τ/N². For the A,y marginal, sum out B first. Before any
restriction its contribution at given A,y is at most h/N² since
the weight β cancels the first sampling denominator, and all z
are in one small class. The B,y marginal is identical in bound.
This explains why weighting by β, instead of counting witness
pairs without normalization, is useful.

Apply (2) to the resulting measure. Summing over patterns and
bins, the expected β-weighted point-pair mass of outcomes with
different plane types but λ<τ is O(τ log²(b)/b). Discard point
pairs for which their conditional chance exceeds γ. The lost
original small-class hit mass has expectation at most
O(γ^(−1) τ log²(b)/b), since the original mass over each point
pair is β. Test (1) gives a power saving again. The filters are
all constant on type tuples, so the cost bound applies even after
the bin restrictions.

For a retained point pair, outside conditional probability
γ+1/(nτ) we have distinct planes and λ≥τ in the corresponding
pattern and bin. As β≥d on the defining summands, the mass of
shared pairs there is at least dτ. Each first endpoint contributes
at most h in second endpoints since the class at A is small.
This proves the lower bound dτ/h in test 2. In fact the number
of distinct first endpoint types is at least n dτ/h.

## 5. Scale consequences and a remaining obstruction

Since d≥τ/2, any successful witness pair of either pattern
requires first endpoint mass at least

    τ²/(2h) = b^(2−3δ)/(2n).

This cannot exceed one. As γ+1/(nτ)<1 for large b, the claimed
small-class exclusion follows. For different meetings this
mass is supported in a flat of dimension at most four. Thus
the environment must satisfy ρ≥b^(2−3δ)/(2n).
When n≤b^(5/2−4δ) the probability of this environment is
O(b^(−δ)) by the bound on Eρ. The total small-class hit
mass per environment is at most h. Consequently we can discard
the entire small-class part on these exceptional environments
at cost O(√(nh) b^(−δ))=O(b^(−δ/2)) by (1). Only the concurrent
pattern can succeed on what remains. If the meeting-point
distribution has masses p_i conditional on y,z, concurrence
has probability Σ p_i²≤max p_i. This proves concentration at
one meeting point as claimed. It is a statement conditional on
the secant, not a preassigned list for a plane.

There is also a useful pointwise refinement. If β≥τ and we
discard the same exceptional patterns as in §4, any successful
separate meeting requires β≤2ρ h/τ for the original pair,
by d>β/2. A concurrent success requires that at least βτ/(2h)
mass of point labels lie on secants through the common direction
with another admissible endpoint. These are geometric tests on
the witnesses even when the ambient dimension is large.

Putting the bounds together, the original linear statistic and
its restriction to the stated tests differ by o(1) in D.
There are only O(log³ N) bin triples, and all power savings
hold for fixed δ. Thus nonvanishing forces a surviving signal,
possibly shared across many bins. The argument leaves large
projected classes rich in heavily witnessed point pairs, and at
sufficiently fine type scales it also leaves small classes with
highly overlapping plane witnesses. It does not prove that these
families have small centered affine averages. SS's character
test can be applied to the surviving kernel, retaining symmetry
in y,z. We do not claim elimination of the whole linear term
or concentration of the full rank-gap count.

## 6. Finite verification

Run `sh replay.sh` with C++17 and UBSan. [check.cpp](check.cpp)
uses the integer rank routine of RL #8217 on 15 nonzero binary
four-vectors and their 55 distinct spanned planes. It enumerates
all primitive secants, distinguishes witness patterns and checks
the two endpoint inclusions for separate meetings. The meeting
direction is found using the two secant generators with coefficients
of magnitude at most three, sufficient by the signed minors of
the rank-three binary intersection system. The two witnesses are
ordered and point pairs are unordered in this check. The shared
integer unit is a common multiple of all positive witness counts,
so transferred masses are compared exactly. The check also
enumerates every four-point subset of every projected class
and verifies dependence. [check.txt](check.txt) reports the totals.
This is a check of the finite transformations only.
