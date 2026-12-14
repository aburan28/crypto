# When two sparse sources of triple gaps compete

Let G be finite abelian of order N. From a uniform k-subset form
all unordered triples with repetition, grouped by sum. A profile
counts triples on three, two and one letters (ABCs, doubles and
constants). X counts unordered pairs of equal-profile fibers with
different rational ranks of their multiplicity rows. We continue
[#8199](https://github.com/isogeny-labs/crypto/pull/8199) with

    k ~ c N^(1/3),   u = c³/6 > 0,   l = |3G|,   h = |2G|,
    k^(3/2) = o(l),   l = o(k^(7/4)).

There are no additional group restrictions. In particular
h≥N/l since 2G contains G[3]. Write π_j for Poisson(u) masses,
R = Σ_{j≥0} π_j π_{j+1}, and define

    S = u R k³/(6l³),    λ = binom(k,4)/(N h²),    ρ = binom(k,4)/h³.

## The two sources

Take independent Poisson(u) variables D_1,...,D_4 and E_1,...,E_4.
For one partner block let

    J = Σ_{i,j=1}^4 1{1+D_i = E_j},     q = Pr(J>0).
    p(D) = 1 − (1 − Σ_{t in distinct values of 1+D_i} π_t)^4.

Given D, sum independent copies of J with these **same D** and
fresh E over a Poisson(ρ) number of partners, independent of D.
Call the result Y_ρ. Put F(ρ)=E[1−exp(−ρ p(D))].

**Hit probability and mean.**

    Pr(X>0) ~ S + λ F(ρ),
    E X → (6u)³/72 · Σ_{j≥0} π_j π_{j+6}.

**Conditional size.** When ρ is bounded, the conditional law
given a hit is within o(1) in total variation of the mixture

| weight before normalization | law |
|---|---|
| S | one gap |
| λ F(ρ) | Y_ρ conditioned on positivity |

For ρ→0 the second law can be replaced by J conditioned on
positivity and F(ρ) ~ ρq. For ρ→∞ the block source dominates,
F(ρ)→1 and

    X/ρ given a hit  ⇒  4 Σ_i π_{1+D_i}.

The positive limiting mean comes from rare grids. None of the
conditional limits implies convergence of conditional means.

**Location.** With scarce partners the ratio of block to seed
probabilities is asymptotic to

    q k² l³/(16 R h⁵).

Indeed k³/N→6u. Thus for h comparable to N/l, blocks are
negligible at l of order k^(8/5) and first compete at k^(13/8).
They dominate above this until the end of the stated range.
At l of order k^(5/3) for such h the partner pool itself crosses
order one. For larger h the ratio formula locates the delayed
competition. The minimal h=N/l is realized by products of
elementary binary and ternary groups, with the two dimensions
chosen to approximate the desired logarithmic ratio up to
bounded rounding factors.

## Controlling all remaining dependencies

Use iid uniform letters, impose cancellation on witnesses and
condition on distinctness at the end. Its probability is
1−O(1/k). Orient gaps from the lower rank. A **seed** is an ABC
whose sum equals all three constant sums. A **good block** is
four letters with the same double and differences from one of
them summing to zero (the other three offsets xor to zero in
G[2]). Each of its four roots z has at target 3z the constant
zzz, three doubles with odd letter z and the complementary ABC.

We first show that lower fibers containing neither source give
O(k^(−9/4)) hit probability. Here and below a block in a fiber
means one of its four root configurations. We give details of
the improvements needed to use the circuit proof of #8199.

Take a minimal rational dependence on s letters. It is connected
by intersections, each letter occurs twice or more, and two rows
share at most one occurrence. Repeats have distinct centers and
are independent by strict diagonal dominance. For s≥48 start
with an ABC and add touching rows introducing fresh letters
until reaching 48 or 49. At least 23 additions after O(k³)
choices each cost O(k²/N+k/h)=O(k^(−1/4)), by solving at
a fresh coordinate. This gives O(k^(−11/4)). For all-ABC
circuits we use the stronger bounds below.

For bounded circuits involving a repeat let r_p be the affine
rank of the rows modulo p. We recall the rank bounds of
[#8199](https://github.com/isogeny-labs/crypto/pull/8199).
At odd primes r_p≥floor(s/2), with r_3≥3 and, for circuits
with constants, r_3≥ceil(s/2). These use the private-letter
count on an affine basis, or on a ternary linear basis when
a constant reduces to zero. Two private letters would have
to reappear together by proportionality of their coordinates.
In the ternary constant case at least one would have to
reappear on a nonconstant row since two constant letters
on an ABC force a seed. At s=6 binary rank two requires
r_3≥4 and at s=9 binary rank at least four is necessary,
by the small-support tests in #8199 after excluding good blocks.

**Binary improvement.** A binary affine basis starts with the
odd singleton of a repeat and covers every letter because no
center doubles twice. Hence s≤3r_2+1. Equality forces that
singleton z and disjoint ABCs with no shared positions at all.
No further singleton or ABC residue can occur since every
odd combination of at least three basis elements has weight
above three. All letters of an ABC must therefore double
with odd letter z. The equations give 2A=2B=2C and
z=B+C−A, hence 2z=2A and a good block. Thus r_2≥ceil(s/3).

**Seven positions.** We claim r_3≥4. Only the case without
constants needs proof. With one double this is the finite
seven-site lemma of [#8198](https://github.com/isogeny-labs/crypto/pull/8198).
Otherwise start a putative four-row ternary affine basis with
two doubles, distinct modulo three. It has at most ten
incidences. At most four private positions and seven sites
force equality, one private position per row and degree two
at the three shared sites. The shared sites give a simple
path on four rows, with doubles at the ends and ABCs inside
(the degrees are 1,1,2,2). Any affine combination on three
rows already has three private entries and a nonempty cut,
so support at least four. Four rows also give at least four.
On two rows a cut of size at least two suffices. A cut of size
one requires a consecutive end pair. Its interior ABC has
two surviving entries, private and cut. Their coefficient must
be one to give a triple residue, forcing the other coefficient
zero by affinity. Hence no extra row exists, impossible since
a dependence here requires at least five rows.

For clarity the cost for any rank bounds r_p≥A at all primes
and r_3≥C≥A is

    O(k^s N^(−A) (l/N)^(C−A)).

The first A Smith factors of differences are units and the
next C−A are injective on G[3]. Take A=ceil(s/3) and
C=max(3,floor(s/2)) for 4≤s≤47, raising C to four at seven
and A to four at nine. At six use (2,4) or (3,3) according
to binary rank. Smaller supports cannot give a seedless
circuit. The exponent s−3A−5(C−A)/4 is at most −9/4
(check 4 through 15, then subtract 5/4 per six additional
sites with the unmodified bounds). This proves the estimate
for repeat circuits. Even k² possible repeat partners give
o(1) mean contribution.

All-ABC circuits cost O(k^(−3)) by the universal unit-factor
bound of [#8196](https://github.com/isogeny-labs/crypto/pull/8196).
As in #8198 the only borderline case is the six-line 3 by 3
grid. The nongrid nine-site term k⁹ N^(−4) l/N is O(k^(−4)),
and the other nongrid terms are O(k^(−4)) by the same
unit bounds and connected prefixes. Grid comparisons in repeat
profiles cost O(k² k^(−3)). Without repeats the grid has
(k)_9/72 placements (falling factorial notation), costs N^(−4)
and has N potential partners. The proof of #8198 still applies.
Old extra equations cost O(l/N) by the ternary grid span,
mixed doubles O(k/h+k/N), and exterior intersections O(1/k).
At the grid target and a uniform different partner, disjoint
exterior ABC degrees converge to independent Poisson(u) counts.
The clean grid has rank loss one and is unique in that fiber.
Matching degrees gives exactly the stated mean limit once
we show the two principal hit sources contribute o(1) to it.

## The seed contribution

A fixed seed costs 1/(Nl). Choose x freely, y with 3y=3x
uniformly, then z=2x−y. Its expected count is asymptotic to
u/l. The probability of an extra seed times the first seed
intensity is O(1/l²) by planting two disjoint or once-overlapping
seeds. Two common letters force a collision.

Use the sparse population proof of #8199 with m=k³/(6l²)→0.
The important refinement here is to charge a bad root **only
when it has a population match**. For j=1,2, a planted color
with no extra letters and j specified other colors with three
letters each costs asymptotically (k³/(6l³))^j by multinomial
sampling. An extra planted-color letter and j matches cost
O_j((k/l)^(1+4j)) by factorial bounds. Conditional on the first
event the finitely many specified positions are sampled on
cosets of G[3], the others independently off the specified
cosets. Their exterior ABC degrees at these targets converge
jointly to independent Poisson(u) variables. Indeed a remaining
triple hits with probability (1+O_j(1/l))/N by conditioning on
its sum. Overlapping distinct triples cost O_j(1/N²) by private
pivots and bounded density ratio. The dependency-neighborhood
Poisson process estimate (Arratia, Goldstein and Gordon,
Theorem 2) has error O_j(k⁵/N²), including same-triple
exclusive events. Exceptional positions contribute only the
planted ABC with probability 1−o(1). Mixed ABCs, collisions,
doubles and extra old equations cost O_j(k²/N+k/h+l/N)
by a fresh unit, doubled pivot or coset letter. Doubling is
invertible on G[3]. Intersecting exterior arrivals cost O_j(1/k).

Pivot out constant columns. Clean disjoint arrivals give one
loss at the seed and none at a partner. The first match moment
is asymptotic to mR, dirty population matches cost o(m) and
the second factorial moment is O(m²). Thus seed comparisons
supply one gap with probability asymptotic to S, with larger
counts of probability o(S). Their mean is at most O(k/l)=o(1).
Here 1/l²=o(S). This argument needs no unconditional
o(m) bound on root failure.

## From a good block to candidate partners

In the iid model four specified letters have equal doubles
with probability h^(−3). Conditional on this, their offsets
from the first are independent uniform in G[2] of order N/h.
The good condition costs h/N more. Thus the expected good
count before removing collisions is λ. A second pool of four
letters with equal doubles has intensity ρ. We count these
pools without imposing goodness.

Plant a good block, using its first letter as a uniform anchor,
two independent binary offsets and their sum. Ignore collisions
for upper bounds but impose distinctness on events being counted.
At any root z, apart from the four forced rows, we want only
disjoint exterior ABCs. Additional constant letters, doubles,
mixed ABCs or intersecting arrivals cost in total

    O(e),    e = k/h + k/l + 1/k.

Indeed another constant costs O(k/l), a mixed double with fresh
center O(k/h), and doubles with fresh odd letter and mixed ABCs
O(k²/N). Two intersecting arrivals cost O(k⁵/N²+k⁴/N²).
The four old constant sums are distinct since tripling acts
as identity on binary offsets. Old doubles are precisely the
prescribed ones at each root, and the four complementary ABCs
give one per root. Exclude also any fresh letter of the same
double color, costing O(k/h). The repeat rows span the four
old columns, so the four roots all have defect one and give
no internal gap.

Any partner has a constant rrr and three doubles. Unless all
three have odd letter r, some double 2x+y=3r has y different
from r, and x,y,r are distinct. We bound the probability
of such a target with even one further double by O(e) under
the planting, for r outside the block.

* If one of x,y is planted the total cost is O(k²/N) by a
  unit pivot or the coprime coefficients 2,3. If both are
  planted use O(k/l).
* Otherwise the first equation costs O(k³/N) summed over
  choices. Given it, x and r are free and y=3r−2x.
  A further double with a new letter costs O(k/h+k²/N).
  On x,y,r alone center r is impossible, x is used, and
  2y+x=3r forces x=y by subtraction. The case 2y+r=3r
  implies 4(x−r)=0, costing at most l/N since 4 acts
  injectively on G[3].
* A further double using a planted position and no new
  letters costs O(1/h+1/N+1/l) by the independent uniform
  block anchor. Its coefficient is 2, 1 or 3.

Consequently, up to O(λe) probability, every block comparison
goes to a disjoint four-set with equal doubles, at one of
its four roots. This gives the crude upper bound λρ for the
probability of such a pair before matching degrees. All good
roots together cost at most 4kλ=o(1) in mean comparisons.

### Error budget

Put T=S+λ min(1,ρ). Then k^(−9/4)=o(S) and λe=o(T).
For ρ bounded below the latter is immediate. Otherwise split
at H=k^(2/5) l^(3/5), where S and λρ are comparable.
For h≤H use e/ρ, increasing in h. For h≥H use λe/S,
decreasing in h. At H the three terms of e/ρ have orders

    H²/k³,    H³/(k³ l),    H³/k⁵,

all tending to zero even at l=k^(7/4). If λ min(1,ρ)=o(S)
the crude bounds suffice. Otherwise along any subsequence
where this term is comparable or larger we have h=O(H)
(or h=O(k^(4/3)) for ρ bounded below), so N/h diverges.
This justifies using genuine distinct binary offsets in the
following asymptotic calculations.

## The common partner pool

Under one good planting count exterior four-sets with equal
doubles. In each fixed ordered factorial moment of order j
the disjoint tuples have expectation

    (k−4)_{4j} / (24^j h^(3j)) ~ ρ^j.

Group any overlapping tuple into connected components by
shared letters. A component with d letters costs
O_j(k^d/h^(d−1))=O_j(ρ (k/h)^(d−4)), since all its colors
coincide. Every nonsingleton component has d≥5. Thus for
ρ→0 the second factorial moment is o(ρ), for ρ tending to
a finite positive limit overlaps are negligible at every
fixed order, and for ρ→∞ the second moment divided by ρ²
has negligible overlap term.

Under disjoint planting of these j four-sets each has an
independent uniform anchor and three independent binary offsets.
For fixed j, with probability 1−o(1) the following hold.

1. The sets are ordinary (offset xor nonzero), internally
   distinct and have different double colors from each other
   and the good block. Failures cost O_j(h/N+1/h).
2. All root targets are distinct. Within a block this follows
   from the offsets. Across blocks the cost of equality is
   O_j(1/l) by an anchor. No undesired triple on the planted
   letters hits any of the targets. Across blocks use an
   anchor with coefficient of magnitude 1, 2 or 3. Within
   one block an ABC can hit its missing root only if the
   offset xor vanishes, and hitting one of its own roots
   forces collision. Doubles have target determined by their
   odd letter.
3. There are no mixed arrivals, additional repeats, collisions
   or intersections within the exterior arrivals at these
   targets, by the O_j(e) estimates above. Exterior ABC counts
   converge jointly to independent Poisson(u) marks, independent
   in the limit of the planted values, by the same neighborhood
   bound for any fixed distinct targets with unrestricted fresh
   letters.

At ordinary roots the four repeat rows span the four columns
and there is no internal ABC. The defect is zero. Thus one
ordinary set contributes precisely J comparisons in the limit.
In particular the four degrees D of the good block are sampled
once for the whole pool.

For ρ→0 the disjoint first moment and the o(ρ) bound for
two partners give conditional positive masses
ρ Pr(J=t)+o(ρ) for t≥1 under a good planting, apart from
the O(e) root and candidate error. The probability of an
unclean pair is o(ρ) by the single-pair test. For ρ→b>0
finite, fix the good degrees and sort ordinary sets by their
comparison count from 0 to 16. The disjoint factorial moments,
with the indicator of those good degrees, tend to their
Poisson(u) degree mass times the product of the corresponding
powers of b Pr(J=t | D). Overlaps vanish. The Poisson moment
criterion gives independent counts given D. Truncating D is
valid by its tightness. This yields Y_b. Convergence on these
discrete spaces gives total variation convergence, and coupling
the Poisson pool sizes replaces b by ρ. For diverging ρ the
same first two moment calculations conditional on fixed D
give convergence in probability of the clean count divided
by ρ to E[J | D]. Dirty partners contribute o(ρ) in expected
comparisons by the single-pair test and the cap of sixteen.
Root and candidate failures have probability o(1). The limit
is strictly positive.

Finally, to pass from one planting to unconditional hits,
under that plant a second good block sharing any position
needs an additional letter of its color, costing O(k/h).
Disjoint good blocks cost O(λ). Any simultaneous seed costs
O(k/l+1/l) since the old constant sums are distinct and
a mixed seed needs another letter of a planted tripling color.
After multiplication by λ these errors are o(T) by the error
budget (λ=O(k/h)). Thus we may sum the two positive laws
without double counting, and discard the remaining circuits.
Normalizing for distinctness changes positive probabilities
by a relative O(1/k). This proves the assertions by subsequences,
using λ≫S when ρ is bounded below, since then h=O(k^(4/3))
and l≥N/h.

## Independent finite checks

Run `sh replay.sh` with a C++17 compiler. The sanitizer build
of [check.cpp](check.cpp) reproduces [check.txt](check.txt).

* Exhausting distinct four-sets in binary cosets of sizes
  4 through 64 gives either four internal ABC hits or zero,
  with good fraction 1/(size−3).
* For two Poisson laws restricted to 0 through 11 and
  renormalized, the checker computes all 17 probabilities of
  J twice. It conditions on four ordered good degrees and
  convolves four partner scores. Independently it allocates
  both sets of labeled roots by degree, adding the product
  of their occupancies at each step. The two methods agree
  within 1e−12 and recover the corresponding mean 16R.
  At u=1 the truncated hit probability is 0.9036324. Assuming
  independent cells would give 0.9793210. With a Poisson
  pool of mean one the common-root calculation gives 0.5915360.

The cutoff k^(7/4) is a proof limit. At that scale the
bounds for repeat circuits on five, eight and eleven letters
can reach the seed scale when h is large. Determining which
rank patterns are realizable and which have partners is needed
to extend the uniform result.
