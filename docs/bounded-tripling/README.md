# Bounded tripling populations and the last abundant partners

Let G be finite abelian of order N. Group unordered triples with
repetition from a uniform k-subset by sum. The profile of a fiber
counts triples on three, two and one letters (ABCs, doubles and
constants). Let X count unordered pairs of equal-profile fibers
with different rational ranks of their multiplicity rows.

Following [#8198](https://github.com/isogeny-labs/crypto/pull/8198),
take k ~ c N^(1/3), u=c³/6>0 and set

    l = |3G|,   h = |2G| ≥ N/l,   v = k/l,   m = k³/(6l²).

Write π_j(t) for a Poisson mass, omit t at u, and put

    R = Σ_j π_j π_{j+1},    B = (6u)³/72 · Σ_j π_j π_{j+6}.

All sums start at zero. D has law Poisson(u). No decomposition
hypotheses on G are needed.

## Results

**Bounded populations.** If l/k → a in (0,∞), take P independent
of D with law Poisson(1/a). Then

    Pr(X>0) ~ u/l,
    X/k | X>0  ⇒  a π_{3+P}(1/a) π_{1+D},
    E X → B + u R Σ_i π_i(1/a) π_{i+3}(1/a).

**Sparse populations.** If k=o(l) and l=o(k^(8/5)), then

    Pr(X>0) ~ (u/l) E[1−exp(−m π_{1+D})],    E X → B.

The following laws are conditional on X>0.

* For m → ∞, X/m converges in distribution to π_{1+D}.
* For m → b in (0,∞), mix Poisson laws with intensity b π_{1+D},
  then condition the resulting law on positivity.
* For m → 0, X tends to one in probability. The hit probability
  is asymptotic to u R k³/(6l³).

Thus the second transition is at l of order k^(3/2). A planted
triple usually has exactly three letters of its color in the sparse
regime. The pool of other three-letter colors shrinks to order one
here. The positive grid term B in the mean comes from a much
rarer event and is invisible in all these conditional limits.

## Uniform control of the competing circuits

Throughout the proof take l≥εk and l≤k^(8/5). Constants may
depend on ε and compact positive bounds on k³/N. We show that
gaps whose lower-rank fiber has no seed have probability at most

    O(k^(−2) + l²/k⁵).

A seed is an ABC whose sum equals all three of its constant sums.
The bound is o(min(1,m)/l) for l=o(k^(8/5)). For the mean,
seedless lower fibers contribute B+o(1). The following details
strengthen the error estimates of #8198.

Use iid letters, imposing cancellation on every witness since
the subset law conditions on distinctness, of probability
1−O(1/k). Distinct rows with equal sum share at most one
occurrence. Select a minimal rational dependence in the lower
fiber. Its rows are connected by intersections and each of the s
letters appears in at least two rows. Repeats (doubles and
constants) have different centers and are independent by strict
diagonal dominance, so an ABC occurs. For s≥30 start at an ABC
and add touching rows introducing fresh letters until reaching
30 or 31. Each step costs O(k²/N + k/h)=O(k^(−2/5)) by solving
at a fresh coordinate. There are at least 14 steps after O(k³)
initial choices. This costs O(k^(−13/5)), enough even with k²
partners for repeat profiles. For all-ABC circuits we use the
stronger unit-pivot bound below.

### Affine ranks

For bounded s let r_p be the affine rank of the circuit rows
modulo p. If r_p≥A at all primes and r_3≥C≥A then a pattern
costs at most

    k^s N^(−A) (l/N)^(C−A).

Indeed the first A Smith factors of the differences are units,
and the next C−A are injective on G[3]. We treat circuits
involving a repeat here. At each odd prime other than three an
affine basis starting with a repeat covers all letters. Two
private letters on a basis row would always occur together,
violating cancellation on their second occurrence. Counting
incidences gives 2s≤4(r_p+1)−1, hence r_p≥floor(s/2).
The same holds at three without constants, and then r_3≥3
by the ternary plane lemma of
[#8189](https://github.com/isogeny-labs/crypto/pull/8189).
Indeed there are at least five rows since an ABC needs three
opposite-sign rows and each needs at least two on the original side.

**With constants**, the ternary affine hull contains zero.
Take a linear basis of r_3 nonconstant rows. It covers every
letter since an active constant must meet another row. No
nonconstant row contains two letters with constants at this
target. For an ABC two force the third by tripling the sum,
giving a seed. A constant at a double center forces a collision.
Thus of any two private letters at least one would need another
nonconstant occurrence, again impossible. Hence 2s≤4r_3.
For s=4 equality with r_3=2 would need two ABCs sharing two
letters. For s≤3 the required ABC leaves no room for a double
and dependence would require a seed. This proves r_3≥3 here too.

In binary reduction a repeat is its odd singleton. Every letter
is still covered since a center cannot double twice. A basis
starting with a singleton gives r_2≥ceil((s−1)/3). We refine
three small sizes. Charge separately the configuration

    ABC,  AAz, BBz, CCz    with z external.

It forces 2A=2B=2C=2z and zzz in the fiber. It costs O(k/h²)
in expectation by choosing A,B,C with equal doubles then forcing
z=B+C−A. This is O(l²/k⁵) with at most k partners.

* At s=6 or 7 and binary rank two, four occupied residues
  would have xor zero. Three ABCs have xor weight at least
  three by cancellation, two have xor weight at least four,
  and one balanced by three singletons covers just three
  letters. Thus there are two ABCs and one singleton z.
  Disjoint ABCs leave one avoiding z whose three letters
  must all double with odd z, already charged above.
  Otherwise s=6, z is external and four private letters must
  double with odd z. The four doubles have ternary affine
  rank three by their centers. The shared ABC letter raises
  the rank to at least four.
* At s=9 and binary rank three, two different singletons
  would extend to a basis covering at most eight letters.
  Thus a basis has z and three ABCs. Among their ten
  incidences at most one is redundant. No new ABC is possible.
  The xor of three ABCs has weight at least seven, and two
  ABCs xor z have weight at least five (if the ABCs meet,
  z is external). These exhaust new odd combinations.
  There is an isolated ABC disjoint from the other basis
  supports, giving the already charged configuration.

Consequently the following table suffices. The final column is
the cost at l≤k^(8/5) except where shown explicitly.

| s | A | C | upper order |
|---|---|---|---|
| 4 | 1 | 3 | l²/k⁵ |
| 5 | 2 | 3 | k^(−12/5) |
| 6, binary rank two | 2 | 4 | k^(−14/5) |
| 6, higher rank | 3 | 3 | k^(−3) |
| 7 | 3 | 3 | k^(−2) |
| 9 | 4 | 4 | k^(−3) |
| 10, 13 | ceil((s−1)/3) | floor(s/2) | l²/k⁵ |
| remaining 8 through 29 | ceil((s−1)/3) | floor(s/2) | O(k^(−12/5)) |

For the last line substitute the two ranks. Increasing s by six
decreases the exponent by 7/5. All sizes have boundedly many
patterns.

### Partner costs and the grid

Constant profiles have at most k partners. With at least two
doubles in a profile, conditional on any bounded witness the
expected partner pool is O(k + k³/h). Doubles touching its
letters give O(k) targets. Fresh pairs with different odd
letters have a unit pivot and cost O(k⁴/N), those with the
same odd letter cost O(k³/h). This uses iid fresh letters
before imposing distinctness. Thus even O(k^(−9/5)) witnesses
give o(1) comparisons since k³/h=O(k^(8/5)).

For exactly one double and no constants in the circuit,
binary residues are distinct so r_2≥3 from five rows.
Also a binary affine basis starting with the singleton has
no row with two private letters. At most one could disappear
as a center on its next occurrence, so the other would force
them to occur together. Hence r_2≥floor(s/2) by the same
incidence count. This improves the 4, 10 and 13 bounds
(four sites allow at most one ABC by cancellation, so cannot supply five rows with a single double). At seven sites
the [seven-site certificate in #8198](https://github.com/isogeny-labs/crypto/pull/8198)
gives r_3≥4 for one double, gaining l/N. Thus the k² partner
cap still gives o(1).

Finally the all-ABC proof in #8198 uses unit Smith factors
through floor(s/2) and a connected prefix of unit pivots for
s≥16. Its only exceptional nine-site ternary rank-four
circuit is the six-line grid. Nongrid witnesses therefore
cost O(k^(−4) + k⁹ N^(−4) l/N)=O(k^(−4)). Grid witnesses
cost O(k^(−3)), negligible with k² partners in repeat profiles.
For profiles without repeats the same planting gives

    (k)_9 N/(72 N⁴) · [Σ_j π_j π_{j+6} + o(1)] → B,

where (k)_9 is a falling factorial. In detail, the grid's
target and four corner entries are free. Old collisions and
extra old rows cost O(l/N) by the ternary grid span test in
#8198. Mixed doubles now cost O(k/h + k/N)=o(1).
All remaining exclusions still cost o(1), including a constant
at the uniform grid target with probability at most l/N.
Exterior ABC arrivals at it and an independent uniform partner
converge to independent Poisson(u) counts by private pivots.
Clean disjoint arrivals leave a unique grid and one rank loss.
This proves both assertions about seedless lower fibers.

## One planted seed

On iid sampling any given ABC is a seed with probability 1/(Nl).
Choose x uniformly, y uniformly with 3y=3x and set z=2x−y.
Its color s=3x is uniform in L=3G. Internal collisions cost
O(l/N). Write T for the number of clean matches to this plant.
We require distinct letters, no doubles at either target,
no extra ABCs using planted letters there and pairwise disjoint
exterior ABCs within each target. We also exclude any exterior
seed there. If the root fails, set T=0. Match the constant
count (population of color 3x) and ABC degree including the
plant. Pivoting out constants proves exactly one rank loss
at the root and none at its clean partners.

For the root alone, failure costs O(1/k+k/h+l/N+1/l).
Indeed exterior intersections cost O(k⁵/N²+k⁴/N²), mixed
ABCs and ordinary doubles cost O(k²/N), fresh doubled
pivots cost O(k/h), old doubles O(l/N) and the expected
number of exterior seeds anywhere is O(1/l). This probability
is o(min(1,m)). Under planting any second seed involving old
letters shares the root color, hence fails cleanliness there.
Ignoring multiple plants on distinct samples costs O(1/l²)
in expected marked plants before conditioning, by counting
disjoint pairs and pairs sharing one letter. Two shared letters
would force a collision.

For clarity, a dirty partner could yield an additional gap.
For l=O(k) their expected count per plant is o(k) by the same
fixed-target bounds (old doubles have probability O(l/N) at
any prescribed target given s). For sparse populations we give
a sharper comparison below. With just one plant every lower
fiber containing a seed is that root. Thus the seedless bound
controls all remaining gaps. For expectations, failed roots
and multiple plants cost o(k/l) after weighting by plant
intensity and using at most k constant partners. Normalizing
for distinctness multiplies iid estimates by 1+O(1/k).

### Conditioning on a few populations

Fix the root and j distinct other colors, with bounded prescribed
exterior populations. Positions in these colors have independent
uniform values on the corresponding cosets of G[3]. All remaining
positions are iid uniform off these cosets. This description
holds given the positions and the root color. Joint exterior
ABC degrees at these targets converge to independent Poisson(u)
variables uniformly in the colors and bounded counts.

Here is a direct verification. Remove the bounded exceptional
positions, including the plant. A remaining triple hits a
prescribed target with probability (1+O_j(1/l))/N since, given
its sum under iid uniform sampling, each letter remains uniform.
Overlapping different triples cost O_j(1/N²) jointly by private
pivots and the bounded density ratio on six positions.
The dependency-neighborhood Poisson process bound of Arratia,
Goldstein and Gordon (Theorem 2) gives error O_j(k⁵/N²)
relative to independent Poisson counts with the actual means.
Same-triple different targets are exclusive. ABCs involving
exceptional positions cost O_j(k²/N+l/N) apart from the
plant, by a remaining unit pivot or one independent coset
letter. For doubles add O_j(k/h), using invertible doubling
inside G[3] for exceptional fresh centers. The three planted
letters alone were treated above. Collisions cost O_j(1/k+l/N).
Extra seeds at these colors must use only exceptional letters.
Hence cleanliness fails with probability o(1) under this
conditioning. The argument includes the root even if its
exterior population is zero.

When l/k → a, specified exterior populations converge to
independent Poisson(1/a) variables by the multinomial formula.
Truncate the populations, then let the truncation grow.
For each fixed j, expanding the falling factorial of T over
ordered partners gives

    E (T)_j / l^j → E [(π_{3+P}(1/a) π_{1+D})^j].

The common root variables are shared across partners. Bounded
moments identify the law of T/l on [0,1]. Its limit is strictly
positive. The dirty comparison estimate then gives the same
scaled law for all matches from one plant. Multiplication by
binom(k,3)/(Nl) ~ u/l gives the first assertion, including
the mean after adding the grid.

### Sparse partners and relative probabilities

Now v→0. First count only when the plant has no extra letters
of its color and each of j specified other bins has three.
The probability of this population event is

    (k−3)_{3j} l^(−3j) (1−(j+1)/l)^(k−3−3j) / 6^j
      ~ (v³/6)^j.

An extra root letter with j matching populations requires
at least one exterior root letter and four in each other bin.
A factorial union bound gives O_j(v^(1+4j)), negligible even
after scaling. The conditional argument therefore gives

    E (T)_j ~ m^j E [π_{1+D}^j].

It also bounds the expected number of additional dirty matches
by o(m) per plant, using j=1 and dropping the degree condition.
For m bounded away from infinity this gives o(min(1,m))
probability error. For m diverging it gives o(1) error after
scaling in L¹, and clean matches already ensure a hit with
probability tending to one. The sparse contribution to the
mean vanishes since m/l=v³/6.

For diverging m use ordinary moments of T/m and the bounded
positive limit. For finite positive m the factorial moments
identify the mixed Poisson law by its exponential moments.
For vanishing m the first two factorial moments give
Pr(T>0) ~ mR and Pr(T≥2)=O(m²). Multiplying positive event
probabilities by the seed intensity is valid since both the
multiple-plant and seedless bounds are o(min(1,m)/l).
This proves the claimed results along every subsequence.

## Finite checks and scope

Run `sh replay.sh` with a C++17 compiler. The sanitizer build
of [check.cpp](check.cpp) reproduces [check.txt](check.txt).

* The first table uses successive binomial atoms for the first
  two factorial moments of equal-population partner counts,
  divided by the corresponding Poisson-population predictions.
  Both sums stop at 60 extra root letters (v≤1, tail bounded
  by 1/61! before partner factors). At k=90000 both ratios
  are within 0.0004 of one.
* The second table directly enumerates arrivals in 10000
  planted subsets per group at k=60 in F₃^d × C_l, q=3^d.
  Translate the first planted point to zero and draw its
  nonzero companion and opposite, then fill without replacement.
  It counts clean matches, assigning zero to failed roots.
  The comparison proxy mixes Poisson partner counts with mean
  l π_{3+P}(v) π_{1+D}(k³/(6N)), using independent Poisson
  inputs of means v and k³/(6N). It interpolates the two
  regimes. These small samples show appreciable finite losses.
  For q=81 and l=445 the clean hit frequency is 0.0168 against
  proxy 0.0293. About 23% of roots fail the cleanliness test.
  The simulation checks the planted calculation, with no
  estimate of the unplanted grid tail.

At l of order k^(8/5), k/h² can reach the sparse hit scale
k³/l³. Four letters with the same double need a matching
profile to produce a gap. Their mere presence no longer gives
a sufficiently sharp upper bound. Whether partner scarcity
delays that competition is open here.
