# Declining partner probabilities and three scales of triple gaps

Let G be finite abelian of order N. Choose a uniform k-subset and
group unordered triples with repetition by sum. A profile counts
triples on three, two and one letters (ABCs, doubles and constants).
X counts unordered pairs of equal-profile fibers with different
rational ranks of their multiplicity rows. We follow
[#8203](https://github.com/isogeny-labs/crypto/pull/8203) in the range

    k ~ c N^(1/3),   v=c³,   u=v/6,   c>0,
    h=|2G|,    k^(3/2)=o(h),    h=O(k^(5/3)),
    l=|3G|,    k^(3/2)=o(l),    l=O(k²).

Put π_j=Pr(Poisson(u)=j), R=Σ_j π_j π_{j+1}. All random inputs
below are independent except where explicitly shared.

## Hit and size laws

Use the following table as a measure on hits. Multiply each
weight by its score law restricted to positive values, discarding
zero **before** normalizing the sum. For the last two rows
the displayed scale divides the score, and both limiting
scores are positive almost surely.

| Source | Weight | Scale | Score on that scale |
|---|---|---|---|
| Tripling seed | S=u R k³/(6l³) | 1 | 1 |
| Good block with fifth letter | v k²/(24h³) | 1 | K |
| Five-letter source, two pairs | v³ R k²/(16h³) | 1 | 1 |
| Five-letter source, three centers | v² k²/(12h³) | 1 | L |
| Six-letter dependence | v³/(6k³) | k²/h | (v/2) π_{2+D} |
| Grid | v⁴/(72k³) | N | π_{6+D} |

Here D has law Poisson(u). For K draw five Poisson(u) degrees
D_1,...,D_4,E and count equalities 1+D_i=E, sharing the last
degree. Given D, draw L with law Poisson(v π_{1+D}).

**Probability.** Pr(X>0) is asymptotic to the sum of the weights
times their positive probabilities. For instance the L row gets
factor Σ_d π_d (1−exp(−v π_{1+d})). Thus there are no extra
invariant-factor parameters in the leading result.

**Conditional law.** Divide these positive masses by their total.
Up to vanishing probability given a hit, the rows specify disjoint
sources with those mixing weights up to o(1). On each source of
nonvanishing relative weight X divided by its scale converges
in distribution to the given positive law. For the first four
rows this is total variation convergence. Equivalently separate
the three scales at any two thresholds tending to infinity
strictly between consecutive scales in the sense of ratios.

For h=o(k^(5/3)) the first four rows suffice. At h ~ b k^(5/3)
and l ~ a k², a,b>0, every row contributes at order k^(−3).
The conditional count then has genuinely different scales.
As before E X → (v³/72) Σ_j π_j π_{j+6}. The grid alone
supplies this limit.

## Inputs and probability budget

Count iid uniform letters and condition on distinctness, which
has probability 1−O(1/k). Impose cancellation on witnesses since
rows with the same sum cannot share two occurrences. Write

    θ=k³/h²,    B=G[2],    T=S+k²/h³.

Then θ→0, θ is at least a constant times k^(−1/3), and T is
at least a constant times k^(−3). With boundedly many
prescribed letters, remaining ABC degrees at distinct fixed
targets converge to independent Poisson(u) variables. The
dependency-neighborhood Poisson bound (Arratia, Goldstein and
Gordon, Theorem 2) costs O(k⁵/N²) by private unit pivots.
Intersections, mixed ABCs, collisions and further repeats cost
O(k²/N+k/h+k/l). We call this the fixed planting estimate.
At clean targets disjoint exterior ABCs add full rank.
For old equations with coefficient of magnitude at most six,
odd coefficients act injectively on B and those prime to three
on G[3]. Also |6G|=hl/N→∞. Thus a nonzero coefficient gives
o(1) under a free uniform pivot. When a rate is needed below,
note that |6G|≥h l/N and in particular
1/|6G| need not be o(θ) for the entire range.

As in [#8201](https://github.com/isogeny-labs/crypto/pull/8201)
a seed is an ABC whose sum equals all three constant sums.
The planted population argument there needs k/h+l/N+k²/N=o(1)
and k³/l²→0. It gives one gap at rate S and larger seed scores
of probability o(S). A good block consists of four letters of
one double color (same 2x) whose offsets from one of them
sum to zero. The five-letter pattern has, after translation,

    0, d, a, a+d, 2a,       d uniform in B, a uniform in G,

at target 2a. The ABC on d,a,a+d lies in the span of the
four doubles. The unordered pair a,a+d gives the factor 1/2
in the intensity H_5=(k)_5/(2hN²). Here and below falling
factorials count assignments of different indices.

## Relative scores from #8203

### Good blocks

The block intensity is λ=binom(k,4)/(Nh²). A separate
ordinary four-set costs O(k⁴/h³)=o(k/h) per planting.
One additional letter of that color costs asymptotically k/h,
and a second costs O((k/h)²). In a five-set of distinct binary
offsets just one four-set can have zero xor. The five root
targets each have one constant and four doubles spanning the
five columns. Only the four original roots have a forced ABC.
The fixed planting estimate gives K.

For precision, the error before multiplying by λ in the
accidental-double argument of #8203 is

    o(k/h) + O(k/l).

Indeed at an old root a fresh center with another old odd
requires a binary difference in 2G, paying O((k/h) h²l/N²)
since B ∩ 2G has size at most hl/N. The factor h²l/N²=o(1).
At an outside root r a double 2x+y=3r with y different from r
costs O(k²/N+k/l) if it touches the plant. Otherwise its total
cost is O(k³/N). Given it, two more doubles are needed.
An old-only second double costs O(l/N+1/h+1/l) by translation
to r=0 and the independent block anchor. A new odd costs
O(k²/N). A fresh center with old odd costs O(k/h), after
which a third double costs O(k/h+k²/N+h/N), since using
that center as odd fixes a uniform coset letter. These bounds
also control additional partners on a scored planting. Finally
λ k/l=o(T): for l≥h use comparison to λ k/h when l/h→∞,
and for l=O(h) compare to S using O(l²/(kh²)).
This proves the second row including the error rate.

### Five letters

We prove the following under one planting. On positive counts
the law of the matches is, up to o(θ) in total variation,

    θ [(vR/8) δ_1 + (1/6) law(L) restricted to positive values].

The old test needs some care if l grows more slowly than h.
Translate the letters to 0,d,a,a+d,2a with 2d=0 as in #8203.
Old triple sums are ja plus a binary offset with 0≤j≤6.
At the source target 2a only discrepancies through four
occur. At other targets differences of magnitude at most
five give old accidents of probability O(h/N+l/N)=o(θ).
The remaining possible equality 6a=0 or d can only join
the constant on 2a to a target formed entirely from 0,d.
Such a target has at most two double rows even after this
addition. It cannot supply a four-double partner. Thus
no relative estimate on the image of six is needed.
All remaining fixed planting errors are o(θ). Thus the source has one
forced ABC and degree 1+D with the usual Poisson limit.

Group four doubles by their odd letters, equivalently by
center colors. The exhaustion argument of #8203 needs the
following refinements for this smaller scale. For fresh letters
only, directed cycles from centers to odds cost
O(k³/(Nl)+k⁴/(N² |5G|))=o(θ) by iterating x ↦ t−2x at
target t (two-cycles contradict cancellation). In the acyclic
case expose groups in topological order of their destinations,
so each odd is new. The first group of size j costs O(k A_j)
and later groups O(k A_j/N), with

    A_1=k,    A_2=k²/h,    A_3=θ.

A group with an earlier center replaces A_j by (k/h)^m for
m new centers. At size three at most one center was exposed
so this is o(θ). Other overlaps also save a vanishing factor.
The costs for 2+2, 3+1, 2+1+1 and four singletons are
O(θ), O(θ), O(k/h), O(1/k). A four-set of one color anywhere
costs O(k⁴/h³). Hence only the first two types with six
different positions need consideration.

For completeness the five planted letters cannot change this
estimate. Discard fresh letters of old colors and extra arrivals
at any old-only double target by the fixed planting bound.
The original target is the only old one with four doubles.

* With old centers but no old odds start at an old group.
  Its size is at most two and costs O(k) instead of O(k A_j).
  This saves a vanishing factor, and later old groups only
  decrease the bound.
* With both an old center and an old odd take the fresh odd y
  of an old center. It lies in a prescribed coset of 2G, at
  cost O(kh/N). A center pointing to the old odd is fresh.
  If different from y it costs O(k/h) more. If y itself it
  is fixed by subtraction, costing O(k/N) overall.
* With only old odds among old sites, all odds old costs
  O(k⁴/h³). Otherwise let f centers have fresh odds and
  expose these groups first. Pay h/N on the first odd for
  its prescribed coset. For f=1 the bound is
  O(k²(h/N)(k/h)²), since two more centers are new.
  For f=2 in one group it is O(k A_2(h/N)(k/h)).
  For two singleton groups it is O(k³ h/N²) before exposing
  the last two centers. If either is new gain k/h.
  Otherwise the first fresh odd y is itself a center pointing
  to an old odd, so is fixed given the first center, saving
  1/h over the coset bound. For f=3 the single group costs
  O(kθ h/N), two groups O(k³ A_2 h/N²) and three
  O(k⁶ h/N³) by the exposure rule. All are o(θ).

For 2+2 the expected number of fresh pair targets is
(k−5)_6/(8h²N) ~ vθ/8. Under a single such planting,
another target of that type has probability o(1), and so
does a triple of equal-color centers. For 3+1 first plant
the triple (core) alone, with intensity asymptotic to θ/6.
A second core or a pair target costs o(1) conditionally.
At a core of color U the ordered choices x,y,w giving
U+y=2x+w are called leaves. For each fixed order j their
disjoint factorial contribution tends to v^j. Thus it
is essential to retain an entire Poisson family at one core.

Here are details for using the joint moment proof of #8203
after removing the small prefactors. A partially old core
costs O(k/h). For a pair target a center pair costs at most
k²/h when fresh, k/h with one new member, and one otherwise.
A fresh odd saves k/N or k²/N for one or two fresh odds.
With both odds old, a fully new pair saves 1/h. Thus partial
reuse is o(1), and the same holds for a leaf by k²/N or k/h.
Wholly old steps cannot add a new object on a generic disjoint
planting. Each equation uses two odds y and w=y+2P−2Q
with free y and center representatives P,Q. Modulo two in
the free coefficients, two candidate odds must come from
the same pair y,w or from one center class. Different members
of one center class leave a binary offset. A pair y,w fixes
its two center classes and their orientation up to exchange.
These tests also exclude old ABC arrivals as in #8203:
one designated odd and two members of another parity class
leave either a nonzero offset or twice another free odd.
All nonidentity tests have vanishing probability by the
small-coefficient bounds. The first unintended overlap
therefore costs o(1) and the remaining steps are bounded.
Independent translation separates the source plant.

The fixed planting estimate now gives independent degree
marks, with matches selected at probability π_{1+D} given
the source exterior count D. For one pair this averages
to R. For leaves the marked factorial moments given D=d
tend to (v π_{1+d})^j. These determine the Poisson law
and truncation in D is valid by tightness. This proves
the relative score calculation. Multiplication by H_5
gives the two five-letter rows.

## Removing the other repeat circuits

Take a minimal rational dependence on s sites. It is connected,
each site occurs at least twice, and it contains an ABC since
repeats have different centers and are independent by strict
diagonal dominance. Assume it uses a repeat and its fiber
has neither seed nor good root. Use r_p for affine rank
modulo prime p. We detail the improvement to the table of
[#8201](https://github.com/isogeny-labs/crypto/pull/8201).

If all ranks are at least A and r_3≥C≥A, a bounded pattern costs
O(k^s N^(−A) (l/N)^(C−A)) by Smith factors. Odd ranks are at
least floor(s/2) by the private-site lemma there. The old table
leaves only s=4,6,7,8,9,10,11,13,14,17 at order k^(−3)
besides the already treated five-letter pattern. The binary
rank-two six-site exception costs O(1/h²)=o(k^(−3)).
All larger supports are covered by the same table and
38-step prefix bound. We sharpen each equality case.

### An extra factor of two

If r=r_2<floor(s/2), some two centers i,j pointing to the
same odd letter have e_i−e_j outside the binary difference
space. To prove it, take a binary affine basis containing
all t different singleton residues of repeats and write
b'=r+1. These rows cover all sites since centers cannot
double twice. An ABC with two or more private sites (sites
unique to this basis row) forces each such site to be a
double center. Their binary coordinates agree in every
row, so they cannot occur again as odds or together on
another ABC by cancellation.

Suppose no such pair i,j exists. For a row with two private
sites, any center sharing their odd must belong to that same
pair, otherwise the difference separates the two private
coordinates. Thus the pair uses at least one singleton
unavailable to other such rows. For three private sites no
pair among them can share an odd, since its difference
separates the third. Thus each row with j≥2 private sites
uses at least j−1 exclusive singleton residues. There are
at most b'+t private sites altogether. Counting incidences
gives 2s≤3b'−2t+b'+t, hence s≤2r+1, a contradiction.

Use r independent binary differences and this extra divided
difference to obtain a minor of valuation one after restoring
the factor two. Since all odd ranks exceed r, Smith factor
r+1 is exactly two. This replaces one l/N bound by 1/h.
In the cases 8,10,11,13,14,17 this saves the required
power (use 1/h=o(k^(−3/2)) versus the worst O(1/k)).
If the binary rank is already at least floor(s/2), unit
factors alone give o(k^(−3)) at these sizes.

### Four and seven sites

On four sites just one ABC fits. In a seedless dependence
all four repeats must occur: three would have to balance
the ABC from the opposite side and hence use no fourth
letter. Write z for the extra site. If zzz occurs, every
ABC letter i either has iii or iiz. At most one has iii
or the ABC is a seed. If one does, the other two have double
2z and the sum forces 2i=2z, hence i=z. Otherwise we have
a good block. If zzi occurs, iiz is impossible by cancellation,
so iii occurs. Translating i to zero gives 2z=0. The two
remaining letters must point to z and sum to zero, giving
a cyclic four-set 0,a,2a,−a of order four. It costs
O(k⁴/(N² |4G|))=O(k^(−3)) since |4G|≥N/l.
At each root the same translated configuration has one
constant, three doubles and one ABC, so no internal gap.
With probability 1−o(1) these roots are clean. An outside
partner requires a fresh four-set of one color or an
accidental off-root double with two more doubles. Both have
probability o(1) by the earlier estimates (the anchor is
again uniform and fresh old-color letters cost O(k/h)).
Thus even potentially large four-torsion gives o(k^(−3)) hits.

At seven sites r_2≥3 and r_3≥4 by [#8200](https://github.com/isogeny-labs/crypto/pull/8200). Every prime p≥5
also gives rank at least four. Otherwise start a four-row
affine basis with two repeats if available. The incidence
count requires at least ten occurrences since no basis
row can have two private sites. A constant plus another
repeat is impossible. With two doubles equality forces
one private site per row and degree two at the remaining
three sites, forming a simple path on rows with doubles
at its ends. Three nonzero coefficients of an affine
combination leave three private entries and a nonempty cut.
Two need a cut of size one and hence a consecutive end
pair. Its ABC contributes two surviving ones, so its
coefficient is one, forcing the other coefficient zero.
Four leave too many entries. A sole constant with three
ABCs gives an isolated constant and a triangle by the same
count. Any combination using the constant and some ABC
has support at least four. The basis thus cannot extend
to the connected circuit. A sole double is checked below.
Consequently the fourth Smith factor is one or a power
of two. To exclude high powers when binary rank is three,
the binary check below shows that a divided difference
outside the difference space always exists. Thus the fourth
factor is at worst two, yielding O(k⁷/(N³ h))=o(k^(−3)).

### Six and nine sites

At nine sites ternary rank four with repeats is impossible.
With constants the rank is at least five by #8201, and
otherwise the native enumeration below excludes a double.
A fifth ternary pivot saves l/N on top of k⁹/N⁴.

At six sites after the binary rank-two exception we have
three unit factors. A fourth pivot modulo two or three
saves at least min(N/h,N/l) as a divisor of the probability
bound, by injectivity on the corresponding kernel. Thus we
need only ranks three and three. With a constant the ternary
linear basis of three nonconstant rows must consist of ABCs
forming a triangle with one private site each. This is equality
in the private-site count of #8201. No other nonconstant row
is possible: two nonzero coefficients leave two private and
two cut entries, three would need all private coefficients
one and would leave shared entries. Each private position
must therefore have its constant. The shared triangle forces
the three ABC coefficients to be zero over the rationals.

Without constants, the certificate leaves just three centers
x_1,x_2,x_3 and three separate odd letters

    t=x_1+x_2+x_3,     y_i=t−2x_i.

The two ABCs are the centers and the odds. Twice the first
plus the second equals the sum of the three doubles. The
doubles and the center ABC are independent by the odd columns.
There are (k)_6/6 placements with cost N^(−3), hence intensity
η ~ v³/(6k³). Under planting the centers are iid and the odds
forced. Only the displayed five rows occur at t with probability
1−o(1) before fresh arrivals. Indeed in free center coordinates
the six forms are e_i and 1−2e_i, where 1 is the all-ones
vector. Comparing coefficients gives exactly the two ABCs
and three doubles. The distinct forms have distinct values,
double colors and tripling colors with probability tending
to one by the small-coefficient tests. The fixed planting
estimate leaves degree 2+D and defect one.

### Partner counts for the six-letter pattern

Let M=k²/h→∞. The leading supply of partners with three
doubles comes from one pair of equal-color centers P,Q
and one singleton center x, with different odds y,w:

    2P=2Q,    2P+y=2x+w.

On five distinct fresh positions these templates have expected
count (k−6)_5/(2hN) ~ (v/2) M. Under disjoint planting of one
or two templates the targets are clean, with asymptotically
independent Poisson(u) ABC degrees, also independent of D.
To see this, sample P,x,y freely and Q=P+d with d uniform
in B. The other odd is w=y+2P−2x. A triple at this target
must use one of y,w by its y coefficient and then twice the
correct center class. Using P and Q together leaves d, so
there is no forced ABC. Other planted sets are separated by
independent translations. The three repeats are independent.

For the second moment, after exposing one template the total
cost of another touching a fixed old set is o(M). A center
pair costs O(M), O(k/h) or O(1) according as two, one or
no sites are new. A new odd saves k²/N or k/N for two or
one new odds, and the singleton center costs at most k.
Any partial reuse with a new odd is therefore o(M).
With both odds old a fresh singleton center costs k/h,
and if it too is old a fully fresh pair saves 1/h. This also
bounds five-position templates meeting the original six sites.

Here are details for other partner shapes under the planting.
No fresh letter shares an old color except with probability
O(k/h), and no fresh triple of centers has one color except
with probability O(θ). On the remaining event no group of
three occurs. For three separate singleton centers and for
overlaps within the pair-plus-singleton template, direct
acyclic exposure with all sites fresh gives O(1) and o(M)
respectively. A cycle costs o(1) in probability as before.
For templates touching old sites, all targets with an old-only
double number O(1). With both old centers and old odds in
different rows discard the coset event O(kh/N)=o(1).
With only old centers start at one of them, losing a factor
k since its color class is a singleton. With only old odds,
all three odds old costs O(k³/h²). Otherwise expose the f
centers having fresh odds first and pay h/N as above.
For f=1 one further center is new, giving O(k²(h/N)(k/h)).
For f=2 one pair gives O(k M h/N)=O(1), and two singletons
give O(k³ h/N²). All these are o(M). These estimates are
in probability, since a rare triple of equal-color centers
can create many partners.

Given D=d, the first two moments of the clean matched
template count divided by M therefore converge to the first
two powers of (v/2) π_{2+d}. A dirty template contributes
o(M) in expectation before discarding the other shapes,
by the single-plant estimate. Clean targets with these
three doubles have a unique template because the pair is
distinguished. Truncation in D proves the stated conditional
scale and a match with probability tending to one.

## Separating the sources

A second six-letter pattern under a six-letter plant has
probability o(1). For f fresh positions in its three equations
use the columns of the identity on the odds and 2I−11ᵀ
on the centers. Any column has a unit, and the center
matrix has determinant −4. For one or two fresh positions
one unit suffices. For three through five containing an
odd and at least one other position there are two unit
pivots (a center column has no zero entries). For three
centers only use one unit and two further ternary pivots.
Six fresh sites cost O(k⁶/N³). On the same support, comparing
the six linear forms above gives no other target with three
double rows as a formal identity. The only formal equality
class of size three among 2x+y for different letters is at t.
Nonidentity equations have coefficients of magnitude at most
six and cost o(1). This proves uniqueness, including the
unordered choice of centers.

A grid has intensity (k)_9/(72N⁴). By #8201 another grid
under its planting has probability o(1), and its own
comparisons divided by N converge to π_{6+D}. A grid
under a six-letter planting needs at least three fresh
letters. The restricted grid difference matrix has two
unit pivots for three through five fresh sites and four
for six or more, by the projection lemma there, giving o(1).

Under either planting no old double or tripling colors agree
with probability tending to one. For the grid use its target
and upper left four entries as free coordinates. Different
cells have a unit difference coefficient (or a coefficient
two, which also suffices after doubling or tripling). Hence
a mixed seed or block needs a fresh old color and costs
O(k/l+k/h). A mixed five-letter witness needs an old color
match or has just its distinguished w old. In the latter
case the two fresh pairs cost O(M²) and matching w saves
1/h. Fresh witnesses are negligible by their intensities.
This also excludes simultaneous scored sources in the
six-letter and grid rows.

Under a five-letter planting a second copy costs o(θ).
The old test in #8203 excludes a different old orientation
except for O(1/l+h/N). With a fresh w use O((1+M)² k/N);
with w old use O((1+M)²/h+(1+M)²/N+k/h) by fixing a
fresh pair color or one member of the second pair as in
#8203. These are o(θ). A possible coincidence of old tripling
colors with discrepancy six never supplies three equal
colors by itself. Fresh or mixed seeds and good
blocks cost O(1/l+λ+k/l+k/h) apart from the old tests.
On the scored five-set of a good block there is no second
good block or seed except with probability o(1) by color
occupancy and distinct tripling colors.

Thus intersections and multiplicity errors are o(T), with
the larger-scale sources tested from their own plantings.
In particular an unrelated residual hit need only have
probability o(T), since conditional scales are asserted
for sources of nonvanishing weight. Conditioning on distinct
letters changes positive masses by a relative O(1/k).
The mean follows from #8203's estimates: seeds and good
roots have at most k partners, other repeat witnesses at
most k² (the five-letter intensity is O(1/(kh))), and
nongrid all-ABC comparisons have mean o(1). Integrating
the bounded normalized grid comparisons gives the stated
constant.

## Native certificates and limits

Run `sh replay.sh` here. The undefined-behavior sanitizer build
of [check.cpp](check.cpp) with [binary.inc](binary.inc)
reproduces [check.txt](check.txt).

* For six and nine sites without constants start a ternary
  affine basis with one double. For seven sites with just
  one double start there and permit only ABCs afterward.
  At an odd prime all entries on the support are visible.
  Connected growth by touching rows with fresh sites covers
  the support before any further basis completion is needed,
  in the sense that one can first grow to cover it and then
  finish inside it. Fresh coordinates ensure affine independence.
  New names are consecutive. The enumeration also allows
  touching additions without new sites. It keeps independent
  bases, appends all possible subsets of compatible rows in
  the affine hull, and requires two incidences per site.
  Full row rank modulo 101 certifies rational independence.
* At six sites 555 histories give 50 candidate dependent lists
  including repetitions by ordering. Discarding binary rank
  above three leaves 16. Each has three doubles pairing six
  different positions, with the centers and odds the two ABCs.
  At nine sites none survives. At seven sites primes through
  67 suffice. Every four-minor of differences from the sole
  double has magnitude at most 64 by the row norm bound √8.
  Larger primes therefore give the same rank test as 67
  for rank at most three. The lower bound three is already
  known at these primes.
* The separate binary check relabels one odd singleton as
  position zero, completes a binary affine basis with three
  masks of weight one or three covering seven sites together
  with that singleton, and generates compatible lifts in
  the hull. It permits all repeat centers, including constants,
  but rejects a pair at the same odd if dividing its difference
  by two adds a binary direction. No list of at least five
  rows covers each site twice. A four-row circuit would need
  three constants opposite an ABC, excluded here.
* Direct enumeration of the 56 unordered triples on the
  six formal center and odd expressions yields 28 different
  sums, just one with three doubles, of profile (2,3,0).

The result stops at h=O(k^(5/3)). In particular it uses
k²/h→∞ for the six-letter partner concentration and
k/h=o(θ) in several relative comparisons. When h is of
order k² the intermediate scale can merge with the finite
one. Triple targets on three singleton centers then need
to be included alongside the pair-plus-singleton targets.
