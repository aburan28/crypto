# Triple-profile rank gaps at square-root density

Let N tend through primes and k ~ c √N, with 0<c<∞ fixed.
Choose a uniform k-subset of the cyclic group of order N.
Group unordered triples with repetition by sum. The profile
of a fiber counts its ABCs (three distinct letters), doubles
and constants. X counts unordered pairs of equal-profile
fibers with different rational ranks of the multiplicity rows.

We continue [#8207](https://github.com/isogeny-labs/crypto/pull/8207).
Write

    μ = binom(k,3)/N,   H = N/√μ,   γ = (k)_9/(72 N⁴),
    p_j = exp(−c²) c^(2j)/j!,    Q = Σ_{j≥0} p_j².

Here (k)_9 is a falling factorial. Let φ be the standard
normal density. Both μ and γ are of order k.

## Results

**For every fixed c, Pr(X>0) → 1.** In fact X/(γH)
is bounded away from zero in probability: for every ε>0
there is a positive a(c,ε) with limsup Pr(X<a γH)≤ε.

**Below the peeling threshold** we have

    X/(γH) → Q/(2√π) in L¹,      0<c<c_*,
    c_* = min_{0<x<1} √(−2 log(1−x))/x = 2.216036… .

In particular this gives both the sharp mean and concentration.
The constant comes from a grid forcing one dependence, a
normal local mass for a matching ABC degree, and the collision
probability Q of two independent Poisson(c²) double counts.
The theorem makes no assertion of a transition in X at c_*.

We also prove for every c a joint local normal law for ABC
degrees with independent Poisson marks for doubles, and a
structural bound on circuit supports. The proofs below use
these in two different ways. Peeling suffices for the mean
below c_*. For arbitrary c a change of the planted rows
preserves two profiles but changes the rank comparison.

## 1. Local laws with finite marks

Use ordered sampling. Fix a bounded list of different targets,
write D_t for ABC degree, R_t for double count, and set
Z_t=(D_t−μ)/√μ. Allow O(log N) sites fixed to arbitrary
distinct letters and complete uniformly without replacement.
In statements about degrees and marks subtract all-fixed
rows. The degrees at r targets have the joint local law

    μ^(r/2) Pr(D=d) = ∏_i φ((d_i−μ)/√μ) + o(1),                 (1)

uniformly in d. The same conclusion holds for a forest of
r degree differences, using the corresponding differences
of independent standard normals for the density and zero
centering. Here each edge compares two distinct targets and
the edges have no cycle. In particular arbitrary deterministic
shifts are allowed in the O(μ^(−r/2)) atom bound.

For boundedly many fixed sites we can prescribe in addition
the fresh double counts at different targets, and counts of
unordered pairs of fresh letters with any bounded list of
distinct prescribed sums. Multiply the right side by the
probability of these marks under independent Poisson laws,
of means c² and c²/2 respectively. This holds for any fixed
set of mark vectors. All statements allow varying target
values. Doubles using a fixed letter and constants with a
fresh letter have negligible probability even on the local
scale, as explained below.

### Weak laws

On iid free letters the ordinary centered cumulant argument
of #8207 works with k²/N bounded. For each fixed order j,
sum over connected lists of ABC indicators, joining by
shared sites. The first expected count costs O(μ), and
each touching addition with a new site costs O_j(k²/N)
by solving at a fresh unit pivot. Old-only choices are
bounded. This works for products of moments on each partition
by using independent copies for its parts. Disconnected
joint cumulants vanish, so each fixed cumulant is O_j(μ).
The covariance divided by μ tends to the identity since
different ABCs have independent sums by private pivots.
This proves the multivariate central limit by moments.
Deleting O(log N) sites changes centering by O(log N),
and mixed ABCs have mean O(log N+log² N/k), both o(√μ).

Include collision pairs of equal iid letters as a further
mark, with mean tending to c²/2. All pair marks have the
joint independent Poisson limit by factorial moments.
Disjoint edges give the product, and a connected set on
v≥3 sites costs O(k^v/N^(v−1)) by a spanning tree of
equations. Two distinct tests on the same pair are
incompatible or have rank two: use coefficient vectors
(1,−1), (1,1), (2,1), (1,2) and take the first two
types unordered. These estimates also hold against bounded
continuous functions of the normalized degrees. For disjoint
edges fix their values first and apply the weak law on
the remaining sites, with only O(1) sites removed. Thus
the normal and Poisson limits are independent. Conditioning
on zero collisions costs a bounded factor and preserves
the other limits. Hitting any fixed letter has probability
O(k log N/N), so forbidding those letters also preserves
the weak limits.

### Smoothing for any fixed c

Give every free position two iid candidate letters and
an independent fair choice bit. Condition the whole list
of candidates to be distinct and avoid fixed values. This
has probability bounded below for fixed c and gives exactly
the desired selected law. The choice bits remain independent.

A potential ABC specifies three free indices, one option
at each and one of the targets. It is realized on the list
when the specified values sum to that target. Call it
isolated if no other realized potential ABC touches any of
its indices. For each target the iid list has expected
(8+o(1))μ realized events. Given one, the probability
of isolation tends to a strictly positive constant. To see
this, expose the six options at its three sites. With
probability 1−o(1) these values are distinct, no other
internal event holds, and all 6r' shifts t−a are different
for r' targets t and the six options a. These follow from
a free unit pivot given the first equation. Arrivals with
two exposed positions and a new one cost O(k/N). Those
with one exposed position correspond to unordered pairs
of the other options at the specified shifts. Pairs within
a single position cost O(k/N) and may be ignored. The
pair-mark proof above with 2(k−O(log N)) options gives
independent Poisson(2c²) limits per shift. Thus the
isolation probability tends to exp(−12r' c²).

We give the concentration details since ordinary high
probability is insufficient for (1). On the iid option
list the maximum multiplicity of a value is O(log N)
except with probability smaller than any inverse power of N,
by the binomial tail and a union bound. On the same scale
the maximum number of index pairs of options with any
one sum is O(log³ N). Indeed a matching of length
L=⌈log N⌉ at a given sum costs at most
((2k)²/N)^L/L!, and without such a matching the edges
meet its maximal matching of size less than L. The
multiplicity bound controls degrees there. Consequently
each site lies in at most a polylogarithmic number of
realized events. The number of isolated events of one
target has Hamming Lipschitz constant bounded by a fixed
power of log N on this good set. Between two good lists
every changed event touches a changed site and every
changed isolation status either is such an event or meets
one. This argument compares the endpoints directly.

For clarity, any function with bound N^O(1) and Lipschitz
constant L' on a good set extends by taking the infimum
of f(y)+L' dist(x,y) over good y and clipping to its original
range. Its expectation changes by less than any inverse
power. Bounded differences on the independent list then
gives tails exp(−Ω(k/polylog N)) for deviations of order k,
plus the exceptional probability. We can therefore condition
the list on distinctness and avoidance and still have at
least a positive constant times k isolated events at each
target outside an event of probability O_A(N^(−A)) for
every fixed A.

Discard isolated events meeting any possible mixed ABC
or pair-mark test, including all requested double tests.
On a distinct list each prescribed pair equation on free
options gives a matching or a graph of bounded degree
(there are at most two directed roles). The sum tests
from mixed rows use O(log N) shifts. The same maximal
matching estimate, with a union bound over shifts and
equation types, bounds their total size by a polylogarithm.
Tests on one fresh position specify O(log² N) values.
Thus only polylogarithmically many disjoint isolated events
are lost. This proof also permits excluding any bounded
list of further one-site tests from the bits used for
smoothing.

Conditional on a good list, the surviving bits give
independent Bernoulli(1/8) summands, at least a constant
times k per coordinate, independent of all other degree
contributions and marks. The joint characteristic function
weighted by any indicator of the marks is bounded in
modulus by

    exp(−a k Σ_i sin²(t_i/2)) + O_A(N^(−A)),    a>0.

For a forest of differences substitute its transpose
incidence map on frequencies. Each edge frequency is a
signed sum of vertex frequencies on one side of a cut.
By the triangle inequality on the unit circle the resulting
sum of squares controls a constant times the corresponding
sum on edges. Rescaling by 1/√μ, Fourier inversion now
gives (1) and its marked versions by dominated convergence
and the weak laws. This is uniform by taking arbitrary
sequences of targets and using the uniform Fourier bound.
In particular rare tails of the finite marks can be
discarded at local scale by subtracting finitely many
mark probabilities from the unmarked estimate.

We record two conventions useful below. A specified
exceptional one-site test can instead be paid for by
exposing that letter and applying the unmarked local
bound with one extra fixed site. Also a bounded list
of random integer shifts from pair marks may be added
to the free degrees. The weak limits do not change and
the same smoothing bits avoid the marks. Hence the
marked local conclusion applies to the shifted degrees
directly, without a tail estimate for individual atoms
of a random shift.

## 2. Small dependencies and extremal supports

In a fiber any two different rows share at most one
occurrence by cancellation. Every minimal rational dependence
(circuit) is connected by intersections, and every site in
it occurs in two or more rows. The circuit gives an affine
dependence modulo N by taking primitive integer coefficients
whose sum is zero by equal row mass.

Choose an affine basis of b rows modulo N by starting with
a repeat if present and then adding touching rows introducing
fresh sites until all sites are covered. Fresh coordinates
ensure independence. Complete the basis within the support.
No basis row has two private sites, meaning sites occurring
only on it in the basis. Otherwise proportionality of the
two columns forces them to occur together on their second
occurrence in the circuit, contradicting cancellation.

Let s be the support size, R the sum over basis rows of
three minus their number of distinct sites, P the number
of basis rows without a private site and E the sum of
degree excesses above two at shared sites. Then

    2d = R+P+E,     d = 2b−s.

**Deficit lemma.** Every such circuit satisfies b≤5d.
Indeed take an ABC basis row with a private site. There
is a further circuit row using that site. In its affine
representation the coefficients of basis rows with private
sites are determined there. Each nonzero one is a positive
ratio of integers between one and three, and there are at
most three of them. At a site missed by all P nonprivate
rows any nonempty sum of their positive contributions
is nonzero modulo N for sufficiently large primes, uniformly
in b, by clearing denominators. The further row cannot
use either other site of the chosen ABC. Thus both those
sites must be touched by nonprivate rows.

There are at least b−P−R such ABC rows. Shared sites touched
by nonprivate rows can receive at most 3P+E incidences
from the private rows: at a site with m≥1 incidences from
nonprivate rows and total degree 2+e, at most m+e remain.
Consequently

    2(b−P−R) ≤ 3P+E,    2b ≤ 5P+2R+E ≤ 10d.

This rules out all extremal supports s=2b−1 beyond b=5.
At b≤5 the bounded rank tests in
[#8207](https://github.com/isogeny-labs/crypto/pull/8207)
give only the 3 by 3 grid at equality. Explicitly, at
s≤4 no circuit occurs on distinct letters at large primes,
at five the affine rank is at least three, at seven at
least four, and at nine the rank-four certificate of
[#8206](https://github.com/isogeny-labs/crypto/pull/8206)
leaves just the six row and column triples. These tests
are algebraic and independent of the density.

### Counting up to a small linear size

The expected number of nongrid basis witnesses with
b≤αk is O_c(1) for some α(c)>0. To prove this, set
e=2b+1−s=d+1. In the iid model the cost for a given
independent list is N^(1−b). Conditioning on distinctness
costs a bounded factor. Encode a connected list by a rooted
plane spanning tree with ordered triple slots. There are
at most 4^b tree shapes and 9 choices of touching slot
pair per edge. In the resulting 2b+1 slots choose e which
reuse earlier names. Each has at most 3b choices. Thus
after absorbing the binomial bound in a constant, the cost
per b,e is at most

    C_c^b k³ (3b/k)^e.

Here e≥3 for nongrids and e≥1+b/5. For bounded b the
sum is bounded. For b≥20 use e−3≥b/10 and choose α so
small that C_c(3α)^(1/10)<1/2 and 3α<1/2. Summation is
then bounded by a constant times Σ b³ 2^(−b). Counting
bases suffices because each fixes its target. All implied
constants may depend on the fixed c.

## 3. How far peeling controls the circuits

At a target, form the hypergraph on the k sites with one
edge per triple, using just its distinct sites. Delete
vertices of degree below two and their incident edges in
parallel rounds. Every circuit survives every round.

For a fixed number j of rounds, the expected fraction of
vertices left tends to

    x_0=1,     z_i=(c²/2) x_{i−1}²,    x_i=1−exp(−z_i),
    y_j=1−(1+z_j) exp(−z_j).

We give details of the local tree approximation for this
additive model. Around a prescribed site expose all edges
at vertices of distance less than j, counting one edge
as one step. A fixed finite rooted tree shape with m edges
each introducing two new children and I vertices at depths
below j has limiting probability

    (c²)^m exp(−I c²/2) / |Aut(tree)|,                          (2)

with root-preserving automorphisms. There are (k−1)_{2m}
injective placements before symmetry, and the m target
equations cost N^(−m) by the fresh pivots. The same estimate
holds asymptotically on distinct letters. In fact a nonempty
subforest of q edges with nonzero coefficients has at least
q+2 degree-one sites, by the incidence count in each
component. Thus a letter difference cannot be in the row
span, and no other row of mass three can lie in it: two
or more edges already give support at least four and
one allows only the original row. This rules out old
collisions and extra old edges except with O(1/N) probability.

For each of the I interior vertices, fresh pairs must avoid
the shift given by target minus vertex value. These shifts
are distinct. The pair law of Section 1 gives the exponential
factor in (2). Edges involving two exposed vertices and
one new one, or a repeat touching an exposed vertex, cost
O_j(k/N) for the fixed tree, with the constant allowed
to depend on its size. Hence (2) holds. Its probabilities
sum to one because they are the finite-depth distribution
of a tree having independent Poisson(c²/2) counts of
unordered child pairs. This follows by ordering each
child pair and each vertex's children in the branching
construction, then dividing out symmetries. So no tightness
assumption on exploration sizes is needed. On this tree
a nonroot vertex supports its parent for i rounds when
at least one other edge has both children supporting it
at round i−1. The root needs two. This gives the recursion.

The surviving fraction is concentrated uniformly over all N
targets for each fixed j. For a fixed target the maximum
degree is polylogarithmic except with superpolynomially
small probability by the matching bound of Section 1
on pair sums (repeat degree at a site is bounded).
On two good lists differing at one or more sites, a change
in survival must lie in the union of radius j+1 neighborhoods
of changed sites in the union hypergraph: unchanged edges
off those sites are identical. The Lipschitz constant of
the number left is polylogarithmic for fixed j. Apply
the extension and bounded differences argument of Section 1
on iid lists, then condition on distinctness. The mean
fraction has the same limit in the conditioned law since
concentration transfers and the fraction is bounded.
A union bound over N targets is harmless.

For c<c_* the decreasing iteration x_i tends to zero:
a positive fixed point would require
c²=−2 log(1−x)/x². Choose j fixed so that y_j<α/2.
Outside an event of superpolynomially small probability
every circuit has fewer than αk sites. The affine basis
size is at most the support size by equal mass in nonzero
characteristic. We conclude that the expected number of
dependent targets without grids is O_c(1), counting at
most N targets on the exceptional event.

## 4. The count below c_*

For any target t under bounded planting with no all-fixed
repeats there, write A_t for the number of other targets
of the same profile. Then

    E |A_t/H − φ(Z_t) p_{R_t}| = o(1),    E (A_t/H)² = O(1).    (3)

For a proof, first ignore constants at t. In a bounded
standardized degree window, given D_t=d and a bounded
double count R_t=j, the probabilities that one or two
specified other targets match these two counts are
asymptotic to (φ((d−μ)/√μ) p_j/√μ)^i, i=1,2, by (1).
Exclude the bounded list of targets of all-fixed rows
when choosing partners. Mixed doubles and constants at
the tested targets cost o(1) relative to these local
masses by the one-site test in Section 1. The conditional
first and second factorial moments give concentration.
The one- and two-difference bounds give the unconditional
second moment, even if the planting forces repeats.
Tightness and Cauchy–Schwarz therefore remove the truncations
and the rare constant at the root. This proves (3).

A grid consists of the six lines of a 3 by 3 array on nine
distinct indices, all with equal sum. Ignore permutations
within the two parallel classes and transposition. For
its target and upper-left four entries free, the other
entries are forced. Hence its intensity is asymptotic to
γ. The bounded old cells are distinct except at cost
O(1/N), and the completion by other distinct letters
changes the placement probability by a relative o(1)
(the ratio of the two finite marginal sampling densities
tends to one). By the integer tests of #8206 there is no
extra old row at its target except with probability O(1/N).

We record two overlap estimates. Given one grid, another
using f=1,...,8 fresh sites costs O(k^f/N^r) with 2r≥f
by the restricted difference ranks in #8207. With the same
support there are boundedly many choices. This gives O(1)
overlapping grids in conditional expectation. For a
**prescribed** target the rank uses all six lines, so
2r>f on every nonempty restriction by the native check
below. For f=0 at the same target the six old lines have
a unique arrangement up to symmetry and an extra old row
costs O(1/N). Thus even including f=9, another grid at
the same target has conditional probability o(1).
These estimates hold under subset sampling by the bounded
marginal densities.

Write G for the grid count, U for the sum over present
grids of φ(Z_t) p_{R_t}. Disjoint pairs dominate second
moments. Their two targets are distinct with probability
1−o(1) and there are no extra old repeats there with
probability 1−o(1), by independent translations and the
single-grid test. The weak joint limits of Section 1
therefore give

    G/γ → 1,    U/γ → Q/(2√π)    in L².

Indeed the limits for distinct plantings have independent
normal and Poisson marks, with E φ(Z)=1/(2√π) and
E p_R=Q. Overlapping pairs contribute O(γ)=o(γ²).

By (3), the sum of A_t over grids differs from HU by
o(γH) in L¹. Exceptional old repeats and duplicate grid
targets can be discarded by the second moment in (3) and
Cauchy–Schwarz under one planting. Nongrid dependent
targets contribute at most N each, hence O(N)=o(γH)
in expectation below c_*. For the loss from partners which
are themselves dependent, let B count all dependent targets.
We have E B=O(γ) and E G²=O(γ²). On B≤εH lose at most
εHG comparisons. Under the grid-size-biased law the
probability of the complement is at most
√(E G² · E B/(εH))/E G=o(1). Applying (3) there and
sending ε to zero controls this last loss. Each remaining
comparison is counted once, between a dependent and a
full-rank fiber. This proves the asserted L¹ limit.

## 5. Hits without a peeling hypothesis

For arbitrary c the preceding proof still controls U and
the profile counts but can fail at the dependent-partner
step. We give a separate argument using isolated rows.
Work with fixed positive integer r throughout this section.
Choose r ordered pairs of targets (t_i,w_i), all 2r targets
distinct. At each t_i place a grid and at each w_i place
six disjoint ABCs. The latter use 18 sites, with unordered
triples and unordered rows. Across the r pairs use disjoint
sites. Require:

* at these targets the only triples touching the 27r
  specified sites are exactly the designated rows,
* the remaining sample gives no repeats at these targets
  and its ABC degrees agree within each pair.

Call the number of such configurations Y_r. They have
matching profiles. A grid adds rank five and its counterpart
adds six, on columns disjoint from the rest. The grid rank
follows since the coefficients of a relation at every
cell must be negatives of one another across the two
classes. Interchanging which target gets the grid changes
the rank difference by two. For any fixed remaining sample
at most one orientation per pair leaves ranks equal.

### Counting configurations

Write

    J = N² (k)_27 N^(−11) / (72 · 6! · 6^6),
    θ_r = exp(−(2r)c² − (27r)(2r)c²/2),
    a_r = θ_r (2√π)^(−r).

Here J has order k^9. We claim

    Y_r / (J/√μ)^r → a_r in L².                                (4)

For the mean, there are asymptotically N^(2r) target
choices. At fixed targets a grid imposes five independent
equations and the six disjoint rows impose six. Thus the
initial placement count is asymptotic to J^r including
symmetry. Given these equations the old values are distinct
with probability 1−o(1) and there are no undesired old
rows at the targets with the same probability. Also all
(27r)(2r) forbidden shifts (target minus old value) are
different with probability 1−o(1). These claims hold even
for prescribed distinct targets. Indeed the homogeneous
fixed-sum grid has row and column sums zero, and the dual
space consists of matrices a_i+b_j. Its nonzero vectors
of support at most three are single constant lines, by
the row comparison argument of #8207. For a disjoint
triple block the same statement holds on each triple.
Consequently no old difference is fixed, and a row on
at most three sites is fixed only on a designated line.
This argument also applies to two independent realizations
at the same list of targets, with each realization having
its own sites.

A forbidden shift must have no pair in the remaining
sample. Mixed rows with two old sites and repeats with
one old site are one-site exclusions. By (1) on r
differences and the independent Poisson marks, the
remaining cost is asymptotic to a_r μ^(−r/2). Indeed
the r differences have independent normal limits of
variance two, all fresh doubles must be absent, and each
shift contributes exp(−c²/2). Fresh constants cost o(1)
on this scale. Exceptional old assignments have the
uniform degree atom bound even without the marks. This
proves the mean.

For the second moment first take two placements with all
targets and sites disjoint across them. Their initial count
is asymptotic to J^(2r). Apply the same calculation with
**only the required shifts**: in each tuple the designated
sites must be isolated at that tuple's own targets. Each
tuple's remaining sample includes the other tuple's sites.
Their one-old-site ABC arrivals give boundedly many pair
count shifts of its degrees, covered by the random-shift
version of (1). Old-only cross arrivals are absent generically
and two-old-site mixed arrivals or mixed doubles are
one-site exclusions. Thus the leading factor is
a_r² μ^(−r), including two separate lists of forbidden
shifts. Requiring isolation across all targets of both
tuples would give a different constant.

Here are bounds for all other terms. Expose the second tuple
one target block at a time after the first. At a new free
target a grid normally costs O(k) including target choice.
If it touches any old site it costs O(1) by the overlap
ranks above. At a specified shared target its total cost
is O(1), including wholly old choices. A six-row disjoint
block at a free target normally costs O(N k⁶). If it meets
an old site choose that row first, at cost O(k²) including
its target, then each further row at O(k) by solving at
one fresh position or using old positions alone. Thus
one saves at least a factor k. At a specified target the
entire cost is O(k⁶). The fixed-size sampling bounds here
are uniform because only boundedly many sites have been
exposed.

If j targets are shared, these estimates save at least
k^j from J^(2r). With no shared targets but a shared
site they save at least k. For the final degree constraints
take a spanning forest in the union of the two matchings
on targets, retaining parallel edges when counting cycles.
The number of removed edges is at most j, since a cycle
requires shared vertices and components have degree at
most two. The probability bound from (1), ignoring
isolation, thus loses at most O(μ^(j/2)) relative to
μ^(−r). All fixed planted rows are known shifts and mixed
rows are included in the local estimate. Since μ is of
order k, all these terms are negligible. This proves (4).

### Orientations after fixing the remaining sample

The two orientations need not have exactly equal completion
counts for a given sample. The following conditional second
moment supplies the needed balance. Fix the unordered target
pairs with an arbitrary initial order within each pair, and
fix the positions for the grid and the independent rows.
Let F be the event that the remaining sample has equal ABC
degrees within pairs and no repeats at those targets. Its
probability is asymptotic to

    exp(−2r c²) (2√π)^(−r) μ^(−r/2).

For each orientation vector σ of length r, draw the old
values independently of the remaining sample, uniformly
subject to the prescribed line equations for σ. Write
p_σ for the probability given the remainder that these
values are distinct, avoid the remainder and satisfy the
isolation requirement. This is the completion probability
after removing the common equation factor. The common
normalization for sampling the old positions without
replacement from outside the remainder is independent
of σ and tends to one relative to iid sampling.

Conditional on F we have, uniformly in the target pairs,

    E[p_σ | F] → z,     E[p_σ² | F] → z²,
    z = exp(−(27r)(2r)c²/2)>0.

For the first estimate repeat the first moment calculation
of (4) with a fixed remainder size k−27r. For the second
use two independent realizations against the **same**
remainder. There are now twice as many forbidden shifts,
but still only one set of degree equalities and double
exclusions. Shifts across realizations are distinct with
probability 1−o(1) by the free-coordinate argument above.
Avoidance of old letters by the remainder is another
bounded list of one-site exclusions. Exceptional assignments
are negligible by the uniform local bound. This proves
the two estimates.

Since r is fixed, all 2^r probabilities are z+o(1) in
conditional L¹. The rank differences of the remainder
are fixed, so at most one vector σ makes **every**
pair equal in rank. Summing completion weights over the
orientations shows that the expected count Y_r^0 with
no gaps in its pairs satisfies

    E Y_r^0 ≤ (2^(−r)+o(1)) E Y_r.

By (4), on X=0 the identity Y_r^0=Y_r now gives
limsup Pr(X=0)≤2^(−r). Letting r grow proves the hit claim.

### A count lower bound in probability

Let V be the number of grid placements with a choice of a
different target matching its ABC degree, ignoring repeats
and rank. By (1) under one planting E V=O(γH) for every c.
Also, with probability tending to one, the largest ABC
degree is O(k). This follows from the polylogarithmic
maximum incidence bound and the Lipschitz concentration
argument of Section 1 applied to each target's degree,
whose expectation is μ, with a union bound over all targets.

Let V_gap count just the choices in V giving a gap with
matching full profile. On the maximum-degree event there
is a constant C_c such that

    Y_r−Y_r^0 ≤ r V_gap V^(r−1) (C_c k)^(6r).

Indeed choose a pair giving a gap, then the other grid
and target choices, and at most six independent row choices
per partner. Repeated counting of one gap by different
grids at an endpoint contributes o(γH) in probability
by the duplicate-target estimate and (3). Even allowing
both endpoints to be grid targets therefore gives
V_gap≤2X+o_P(γH). Fix ε>0. Choose r large so that
Markov's bound for Y_r^0 exceeding a quarter of E Y_r
is below ε/2 asymptotically. Use (4) and take a fixed
large upper quantile for V/(γH). Outside events of
total limiting upper probability at most ε, the displayed
inequality forces V_gap≥a' γH for some a'>0, because
J/√μ is of order γH k⁶. This proves the asserted lower
bound. The constants can shrink very quickly with r and c.

## 6. High density, checks and limits

For c>√6 the mean ABC degree exceeds k by a linear margin.
The same degree concentration used above shows that with
high probability every target has more rows than columns.
Thus the full-rank partner argument cannot extend throughout
this region. The switching proof measures whether ranks
differ without requiring either fiber to be independent.
It gives no matching upper bound above c_*. From (1)
the immediate expectation bound by all equal-degree pairs
is O(NH), larger than γH by order k. Determining the
rank-defect distribution in the remaining core is open here.

Run `sh replay.sh` with a C++17 compiler and undefined
behavior sanitizer. [check.cpp](check.cpp) reproduces
[check.txt](check.txt). It verifies 2r>f for all 511
nonempty restrictions of the fixed-target grid matrix.
After flipping one bipartition's signs this is an oriented
incidence matrix, so its rank is the number of successful
component joins. It also bisects the threshold equation
x/(1−x)+2 log(1−x)=0. The derivative of this left side
has sign 2x−1, giving the unique interior minimizer.

The separate subset simulation at prime N=10007 measures
double counts, five rounds of peeling, and equality of
ABC and double counts at targets 0 and 1. The last
proxy is Q/√(4πμ) with c=k/√N. For k=220 the measured
surviving fraction is 0.483436 against 0.478353 from the
tree recursion. At k=180 it is 0.029959 against 0.012947.
The tie events are sparse in 6000 trials per row. These
tests illustrate finite discrepancies and do not estimate
rank-gap counts or certify a convergence rate.
