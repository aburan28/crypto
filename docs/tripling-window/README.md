# Rare triple gaps when the tripling image grows

Choose a uniform k-subset of a finite abelian group G of order N.
A fiber consists of all unordered triples with repetition having a
given sum. Its profile counts triples on three, two and one distinct
letters respectively. Call these ABCs, doubles and constants. Write X
for the number of unordered pairs of fibers with equal profiles and
different rational ranks of their multiplicity rows. We study

    k ~ c N^(1/3),    μ = binom(k,3)/N → u = c³/6 > 0,
    L = 3G,    l = |L| → ∞,    l = o(k),    n = k/l,    M = l/√n.

This follows [#8197](https://github.com/isogeny-labs/crypto/pull/8197).
All estimates allow arbitrary invariant factors. Constants in O bounds
may depend on compact positive bounds for k³/N.

## Hit law and mean

Use π_j(t) for Poisson masses, omit t at u and write φ for the
standard normal density. For independent standard normal Z and
Poisson(u) variable D put

    W = φ(Z) π_{1+D},    R = Σ_{j≥0} π_j π_{j+1},    E W = R/(2√π).

Then

    Pr(X>0) ~ (u/l) E[1−exp(−M W)].

The following limits are conditional on a hit.

* For M → 0 the hit probability is asymptotic to
  u R √(l/k)/(2√π) and X tends to one in probability.
* For M → b in (0,∞), X converges to a Poisson mixture of
  intensity bW conditioned on being positive. Mix before truncating.
* For M → ∞ the probability is asymptotic to u/l and X/M
  converges in distribution to W.

Thus the transition occurs at l of order k^(1/3). The expectation
has an entirely different leading source. In fact

    E X = B(μ) + u R √(l/k)/(2√π) + o(√(l/k)),
    B(t) = (6t)³/72 · Σ_{j≥0} π_j(t) π_{j+6}(t).

Keeping μ in B allows arbitrarily slow convergence of k³/N.
The constant-profile contribution alone is asymptotic to the
second term. The first term comes from six-line grids on nine
letters with probability O(k^(−3)) of occurring. Consequently
E[X | X>0] ~ B(u)/Pr(X>0), much larger than the typical scale
even above the transition.

## Planting a constant dependence

Work first with k iid uniform letters. Distinctness has probability
1−O(1/k). On distinct samples any two rows of a fiber share at most
one occurrence by cancellation. Orient each gap from its lower rank,
so that fiber has a dependence. A seed is an ABC whose sum s equals
each of its three constant sums. For fixed indices its probability is
1/(Nl). Choose x uniformly, y uniformly with 3y=3x and set z=2x−y.
The chance of an internal collision is O(l/N) since G[3] has odd
order. Other letters stay iid.

For each planted seed count partners t in L other than s with

1. equal populations of colors s and t, using color 3x for letter x,
2. equal ABC counts, using only exterior triples on the k−3 fresh
   letters and adding one at s.

Call this count T. The seed intensity is μ/l. We justify the reductions

    E X_constant = (μ/l) E T + O(l/k + M/l²),
    Pr(X_constant>0) = (μ/l) Pr(T>0) + O(1/k + min(1,M)/l²).

The same probability error holds for any collection of positive
counts. Here X_constant counts gaps with constants in the profile.

First, lower fibers with constants and no seed cost O(1/k) expected
witnesses. Apply the four-row star table of
[#8196](https://github.com/isogeny-labs/crypto/pull/8196) with h=|2G|≥N/l since G[3]
lies in 2G. The final star type is exactly a seed and the penultimate
costs O(k/h²). Each witness has at most l partners.

Under one planting discard collisions, any double at a target in L,
any additional ABC there involving planted letters and intersections
between exterior ABCs within any one such target. The cost is O(l/k)
in probability and O(l/k) in expected lost comparisons **per plant**
for the following reasons. At the root the failure probability is
O(1/k), charged l times. At other targets charge only the affected
comparison. For a fixed target the exterior bounds are O(k²/N)
for doubles and O(k⁵/N² + k⁴/N²) for intersections by private
unit pivots. Mixed ABCs cost O(k²/N). Mixed doubles with a fresh
center cost O(k/h), also O(1/k). A double entirely inside the
plant has sum s plus a difference uniform in G[3], costing O(l/N)
per target. Global collisions cost O(1/k). For hit events the union
bound O(l/k) suffices. In a clean fiber pivot out the constant
columns. Disjoint ABCs then give one rank loss for each seed and
no other losses.

Finally ordered pairs of disjoint seeds cost O(l^(−2)) in expectation.
Sharing one index costs O(k⁵/(Nl)²) by conditioning on that letter.
Sharing two forces a collision. For the iid marked count discard
collisions first as above. Under a double planting on disjoint or
once-overlapping indices the remaining colors are iid. Any given
other bin ties a planted bin with probability O(1/√n), even with
bounded shifts. Condition on their combined fresh population and
use the central binomial bound, with exponentially small lower tail.
Thus deleting all marks on multiple-seed samples costs O(M/l²)
in expectation and O(min(1,M)/l²) for positive events, counting
only marks with a tie. This also covers a second defective partner.
The distinctness normalization is absorbed by the stated errors
using E T = O(M). These errors are little-oh of the respective
leading terms throughout the range.

## Distribution of a mark

For each fixed j≥1 the falling factorial moments satisfy

    E (T)_j / M^j → E W^j.

Indeed the root population m is 3+Bin(k−3,1/l), so
(m−n)/√n tends to Z. Given m, expose j specified other bins in
order. At step i, starting at 1, the tie mass is the binomial atom
at m with k−im trials and probability 1/(l−i). Uniformly for
bounded z=(m−n)/√n this is (φ(z)+o(1))/√n by Stirling's formula.
For m≤k/(2(j+1)) each atom is O_j(1/√n). Larger m has exponentially
small probability by a binomial tail bound. This gives tail control
even after dividing by the small factorial scale.

Condition on these j ties and central m. Given all colors, the
exterior letters are independent on cosets of G[3]. For each of
the j+1 targets t, an exterior ABC is compatible if its color sum
is 3t. Its hit probability then equals l/N. The conditional joint
counts converge to independent Poisson(u) variables after averaging
over the remaining colors. Here are details ensuring uniformity
under the ties.

For any bounded list of different exterior indices every specified
color assignment has probability (1+o(1)) times its iid probability,
uniformly. Sample the specified bin memberships without replacement
from counts m−3,m,...,m and the complement. Complement colors are
iid uniform among the remaining colors. All specified counts are
asymptotic to n and l,n both diverge. Hence each random intensity
(number compatible times l/N) tends to u in L². Under iid colors
different triples have independent sums by private pivots, and the
diagonal term is O(k³ l/N²). The same relative comparison applies
to the first and second raw moments under ties.

Use the dependency-neighborhood Poisson process bound
(Arratia, Goldstein and Gordon, Theorem 2) conditional on colors,
joining indicators sharing a letter. The averaged products of
marginals and joint hits for different overlapping triples sum to
O_j(k⁵/N²), again by the two color equations and private pivots
inside the cosets. Same-triple distinct targets are exclusive and
all same-triple products cost O_j(k³ l/N²). Outside the neighborhood
there is independence. This proves the asserted convergence.
Matching degrees thus gives factor Σ_d π_d π_{1+d}^j. Multiplying
by (l−1)_j and integrating proves the moment formula.

For small M the first two factorial moments give the relative
one-partner estimate. For finite positive M they identify the
mixture by bounded mixing intensity. For diverging M the ordinary
moments of T/M converge to those of bounded W, positive almost
surely. The reductions now give the claims for constant profiles.

## Circuits without constants

We next bound the remaining hit probability by O(k^(−2)).
Take a minimal rational dependence in the lower fiber. Its rows
are connected by intersections and each of its s letters occurs
in at least two rows. Doubles have distinct centers and are
independent by strict diagonal dominance on the center columns.
Thus an ABC occurs. It needs three opposite-sign neighbors,
and each of those needs at least two rows on the original side.
In particular there are at least five rows.

For s≥16 take a connected prefix adding touching rows with fresh
letters until reaching 16 or 17. The initial row costs O(k³)
choices and each addition costs O(k²/N + k/h)=O(1/k) by solving
at a fresh coordinate, allowing a doubled pivot. At least seven
additions give O(k^(−4)) expected prefixes. Below 16 there are
boundedly many abstract patterns.

Use affine rank r_p of the rows over each prime field, i.e. the
rank of differences from one row. A bound r_p≥a at every prime
gives a unit Smith factors and costs N^(−a) in the equal-sum
probability. If r_3≥a+d we gain at least (l/N)^d more since
each additional Smith factor prime to three is injective on G[3].
An affine basis may start at any row and keep adding touching
rows with fresh coordinates until the support is covered,
then finish within that support.

### Circuits containing doubles

At every odd prime start with a double. No basis row has two
private letters. Otherwise these letters occur together in any
row using either, contradicting cancellation and minimality.
Counting incidences in b basis rows gives 2s≤(3b−1)+b,
so r_p≥floor(s/2). Also r_3≥3 even for s≤5 by the ternary
plane argument of [#8189](https://github.com/isogeny-labs/crypto/pull/8189) for
five or more nonconstant rows including an ABC.

In binary reduction a double becomes its odd singleton. All s
letters are still represented since no center doubles twice.
There is at least rank one and rank at least two for s≥6
(a line covers at most four letters here). For s≥7 rank is
at least three. Indeed a plane with four occupied residues
has xor zero. Three ABCs have xor weight at least three by
cancellation, two have xor weight at least four, and a single
ABC equaling the xor of three singletons covers only three
letters. With at most three residues the only way to cover
seven or more letters is two disjoint ABCs and an external
singleton z. Every letter of either ABC then needs to be a
double center with odd letter z. For ABC this gives
2A=2B=2C and z=B+C−A, so 2z=2A and zzz lies in the fiber,
contrary to hypothesis.

The resulting expected witness bounds including label choices are

| s | bound |
|---|---|
| ≤5 | O(k⁵/N · (l/N)²) |
| 6 | O(k⁶/N² · l/N) |
| 7 | O(k⁷/N³) |
| 8 through 15 | O(k^s/N³ · (l/N)^(floor(s/2)−3)) |

The seven-letter line improves by a factor l/N for circuits
with only one double. Indeed a ternary affine basis of size four
starting with that double would have only ABC extensions. The
finite check below rules this out. With at least two doubles the
expected number of possible partner targets after fixing a witness
is O(k). Those using a witness letter in a double cost O(k)
deterministically. Two fresh doubles with different odd letters
and distinct centers have a unit difference coefficient unless
both are swapped, in which case the coefficients are also units.
Their total cost is O(k⁴/N). With coincident odds it is O(k³/h).
These estimates use iid fresh letters before imposing distinctness.
Using k² partners everywhere else gives O(l/k) expected gaps
from circuits containing doubles and O(k^(−2)) hit probability.

### All-ABC circuits

By the affine basis lemma of [#8196](https://github.com/isogeny-labs/crypto/pull/8196),
s≥8 and r_p≥floor(s/2) at every prime. For s≤15 this costs
O(k^(−4)) expected witnesses except at nine letters. There
r_3≥5 also gives O(k⁹/N⁴ · l/N)=O(k^(−4)). At ternary rank
four the finite check leaves exactly the six lines of a 3 by 3
grid. Thus all-ABC circuits in profiles containing doubles
contribute O(k² k^(−3)) to the mean. Without repeats the
nongrid remainder costs O(N k^(−4)).

### Finite certification

[check.cpp](check.cpp) starts with 2a+b on seven positions or
abc on nine. It grows connected lists to four or five rows,
respectively, allowing old-only additions. New letters receive
consecutive names in order of first appearance. Each new ABC
must meet the existing support and share at most one letter
with any row. This includes every required basis, with redundant
histories harmless. Enumerate every ternary affine combination
by freely choosing all coefficients except the first. Adjoin
every resulting ABC compatible with the starting list, even if
the extensions conflict with each other. A circuit would need
an extension and two incidences at every letter. No seven-site
list survives. Of 7344 nine-site histories, 192 survive. For
any survivor lacking full row rank modulo 101 the checker
requires exactly six rows in two parallel classes of three
disjoint lines meeting crosswise once. Full modular rank would
certify rational independence. Each grid has just the row versus
column dependence since the coefficient at each cell equates
its two line weights up to sign.

## The grid contribution

There are (k)_9/72 grids by permuting rows and columns and
transposing. The equal-sum condition costs exactly N^(−4).
Choose the target and upper left two-by-two entries freely,
then complete by the sums. In particular the target is uniform.

Under planting, collisions among old letters and extra old triples
at the target cost O(l/N). To see this, the line span modulo three
consists of matrices a_i+b_j. Any such matrix supported on at most
three cells is zero or constant along a single line and zero off it.
Indeed nonidentical rows differ everywhere, requiring at least
three occupied cells between them, leaving a zero row, and then
all rows are constant. Identical rows give the column case.
Thus no letter difference is in the span. An ABC in the affine
span must be a line, a double cannot belong, and the zero residue
of a constant is excluded since the sole line relation has
coefficient sum zero. Consequently each unwanted equation has a
coefficient nonzero modulo three in the five free parameters
(the completion parametrizes the full equal-sum space also over
that field). This gives the claimed cost.

Fresh collisions, mixed ABCs and doubles cost O(1/k) by the
same pivot estimates as before. A constant at the grid target
requires that target in L, costing l/N. Exterior ABCs at the grid
target are disjoint except with probability O(1/k). In that event
of clean disjoint arrivals there is only one grid in that fiber
and its rank loss is one.

For the partner average choose a second independent uniform
target. Equality of targets costs 1/N. Any triple there using
an old letter costs O(k²/N) in total by uniformity. Constants
cost at most k/N, doubles O(k²/N) and intersecting exterior ABCs
O(k⁵/N²). Its clean rows are independent. For fixed different
targets the joint exterior ABC counts are within O(1/k) in
total variation of two independent Poisson(μ) counts by the
same neighborhood bound, now with unit pivots and no color
conditioning. Removing nine positions shifts the means by O(1/k).
Hence the expected clean grid comparisons equal

    (k)_9 N/(72 N⁴) · [Σ_j π_j(μ) π_{j+6}(μ) + O(1/k)]
    = B(μ) + O(1/k).

Charging every discarded comparison to its planted grid costs
O(1/k) even with multiplicities. The distinctness normalization
also changes this by O(1/k). Together with the circuit bounds this
proves the expansion and the negligible hit error outside constant
profiles.

## Replay and limits

Run `sh replay.sh` here with a C++17 compiler and undefined
behavior sanitizer. [check.txt](check.txt) records the exhaustive
checks and a separate multinomial computation. For a planted
population it sums exact binomial masses up to floating-point
roundoff to compute factorial moments of the number of tied bins
before degree matching. Ratios use M^j (2π)^(−j/2)/√(j+1),
for j=1,2,3. The third ratio is still about 0.91 at l=64 and
k=l³. This checks the occupancy calculation separately from
the asymptotic Poisson argument.

Nothing here gives a uniform relative rate for the normal mixture
approximation or covers l comparable to k. At that boundary
individual colors have bounded populations and the O(1/k) star
bound alone no longer separates the sources of hits.
