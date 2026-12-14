# Four sources of sparse triple gaps

Let G be finite abelian of order N and choose a uniform k-subset.
Group unordered triples with repetition by sum. A profile counts
triples on three, two and one letters (ABCs, doubles and constants).
X counts unordered pairs of equal-profile fibers with different
rational ranks of their multiplicity rows. We continue
[#8201](https://github.com/isogeny-labs/crypto/pull/8201).

    k ~ c N^(1/3),   v=c³,   u=v/6,   h=|2G| ~ b k^(3/2),
    l=|3G|,   k^(3/2)=o(l),   l=O(k²),   c,b>0.

Write π_j for the Poisson(u) masses and R=Σ_{j≥0} π_j π_{j+1}.

## The law

At l ~ a k^(11/6) with a>0 define a finite measure on the
positive integers by adding the following four rows. Each row
contributes its coefficient times the score law **restricted to
positive values**. Do not normalize individual rows.

| Source | Coefficient | Score |
|---|---|---|
| Tripling seed | u R/(6a³) | 1 |
| Good block with a separate ordinary four-set | v/(576 b⁵) | J |
| Good block with a fifth letter of its color | v/(24 b³) | K |
| Five-letter dependence without constants | v²/(2b) | W |

For J take four independent Poisson(u) degrees D_i and four
more E_j. Count all sixteen equalities 1+D_i=E_j. For K count
the four equalities 1+D_i=E against a single independent
Poisson(u) degree E. For W put

    τ = 1/(6b²),    α = v/(8b²).
    D ~ Poisson(u),   M ~ Poisson(τ) independently,
    W | D,M ~ Poisson(π_{1+D} (α + vM)).

If the measure is ν, then k^(5/2) Pr(X∈·) on positive counts
converges to ν in total variation. In particular

    Pr(X>0) ~ k^(−5/2) ν(positive integers),
    law(X | X>0) → ν / ν(positive integers).

The probability that the last score vanishes is

    Pr(W=0) = Σ_d π_d exp(−α π_{1+d} + τ (exp(−v π_{1+d})−1)).

The randomness of M persists even given D. Three centers of
one double color can supply several different partner targets.

**Adjacent regimes.** Throughout the stated range replace
the first row of k^(−5/2) ν by mass S=u R k³/(6l³) at one.
The total variation error is o(S+k^(−5/2)). In particular
above the endpoint the last three rows give the whole limit
at scale k^(−5/2). No further arithmetic parameters enter.
The mean still tends to (6u)³/72 times Σ_j π_j π_{j+6}
from rare grids, as in #8201.

## Reductions and arithmetic

Use iid uniform letters and impose distinctness, of probability
1−O(1/k), at the end. All upper bounds on witnesses require
cancellation (two rows in one fiber share at most one occurrence).
Use color 2x for the double center x. The colors are uniform on
2G and the offsets within a color are uniform on B=G[2],
of order N/h. Nonzero integer multiples of magnitude at most six have diverging
image here. Indeed for odd multipliers use B, for multipliers
prime to three use G[3]. For the mixed case it suffices below
to use coefficient 6, for which |6G|=hl/N→∞.

Here are the inputs from [#8201](https://github.com/isogeny-labs/crypto/pull/8201).
Orient gaps from the lower rank. Outside the following three
witnesses, lower fibers have probability O(k^(−3)).

* A seed is an ABC whose sum equals all its constant sums.
* A good block consists of four letters of one color whose
  offsets from the first sum to zero. Each root z in the block
  has a complementary ABC at 3z.
* The five-letter pattern has letters A,B',z,C,w satisfying

      d=B'−A ∈ B,   C=z+d,   w=2A−z.
      2(AB'C) + zzw = AAz + B'B'z + CCw

  as multiplicity rows. Its target is 2A+z. We distinguish
  z,C and take the pair A,B' unordered.

For the error order, substitute l=O(k²) in the bounded circuit
table of #8201. The six-site exception costs O(1/h²).
The long connected prefix there costs O(k³(k²/N+k/h)^38)
up to a constant. The all-ABC bound is O(k^(−3)).
For means these repeat witnesses cost o(1) even with k²
partners, as does the five-letter pattern of intensity
O(k^(−5/2)). Seeds and good blocks cost O(k/l+k²/h²)
with k partners. The grid proof there uses only
l/N+k/h+k/l=o(1) for the exceptional equations here.
The same seed proof gives a single gap with probability
S+o(S) and larger seed counts with probability o(S).

We repeatedly use the following fixed-plant test. At boundedly
many distinct prescribed targets the ABC counts from fresh
positions converge jointly to independent Poisson(u) degrees.
Overlapping distinct triples have private unit pivots with joint
cost N^(−2). The dependency-neighborhood Poisson process bound
(Arratia, Goldstein and Gordon, Theorem 2) gives error O(k⁵/N²)
including same-triple exclusions. Mixed ABCs, fresh repeats,
collisions and intersections within one target cost
O(k²/N+k/h+k/l) in total. This is uniform over fixed planted
values after checking the old rows separately. For clean targets
exterior disjoint ABCs add their full count to the rank.

## Two ways a good block finds partners

A good block has intensity λ=binom(k,4)/(Nh²). Plant it by
one uniform anchor and two independent binary offsets, using
their sum as the third. At relative scale k^(−1/2) under
this planting there are two relevant events.

1. A disjoint four-set of one color has intensity
   ρ ~ k⁴/(24h³). Overlaps between two such sets require a
   larger color class, costing O(ρ k/h), and disjoint pairs
   cost O(ρ²). The partner color differs from the planted one
   and its offset xor is nonzero except with conditional
   probability O(1/h+h/N). By the fixed-pair calculation in
   [#8200](https://github.com/isogeny-labs/crypto/pull/8200)
   the four original roots each have one constant, three doubles
   and one forced ABC, the four partner roots the same except
   for no forced ABC. The repeat rows span all four columns.
   Matching the degrees therefore gives J.
2. One fresh letter of the planted color costs asymptotically
   k/h. Two or more cost O((k/h)²). Among five distinct
   offsets there cannot be two zero-xor four-sets since the
   omitted offsets would agree. Now all five roots have one
   constant and four doubles spanning five columns. Just the
   original four have the forced ABC, hence the score K.

Conditionally on either planting, other fresh four-sets,
extra old-color letters and additional old equations have
probability o(1). This follows from the bounds above and the
fixed-plant test. In the two-color case a mixed old triple
at a root costs at most max(1/N,1/h,1/l) by the independent
anchor. In the five-letter case old triples are decided by
the xor test. A partner outside these roots would require
another four-set or an exceptional repeat configuration
as bounded next. The joint probability of the two plantings
is o(k^(−1/2)) under the original block, by conditioning on
the fifth letter and using O(ρ+(k/h)³) for a further four-set
disjoint from the original four.

### Sharpening the accidental-double bound

At an original root the crude O(k/h) mixed-double error must
be refined. A fresh center with odd letter the root is exactly
the fifth-letter event. With another old odd letter the
difference of two distinct block letters must lie in 2G.
Its unconditional probability under planting is at most

    |B ∩ 2G| / |B| ≤ h² l / N² = o(1)

because B ∩ 2G and G[3] are disjoint except for zero and
both lie in 2G. Multiply by O(k/h). The other root errors
are O(k²/N+k/l+h/N)=o(k^(−1/2)).

For a new root r outside the planted four, three or more
doubles with odd letter r require a four-set including r.
Otherwise take an off-root double 2x+y=3r, with x,y,r
distinct. A planted x or y costs O(k²/N+k/l) by the unit
or coprime 2,3 pivots. For fresh x,y,r the summed cost
is O(k³/N). Given this equation translate r to zero, so
x=a is uniform and y=−2a. We need two more doubles.

A further double on these three letters alone forces collision
or 4a=0, costing at most l/N. One also using the block but
no fresh position costs O(1/h+1/l+1/N) by its anchor.
A fresh odd letter costs O(k²/N). Thus the second double
can be taken with a fresh center and specified old odd
letter, at cost O(k/h). Conditioned on it the center is
uniform on a coset of B. A third double involving an additional
fresh letter costs O(k/h+k²/N). Without one it must use
the new center as odd letter, since centers cannot repeat
and old-only doubles were already excluded. This fixes the
coset letter at cost h/N. The total error is o(k^(−1/2)).
This proves that the two block terms have intensities λρ
and λ k/h before scoring, with no missing event of that order.

## The five-letter partner pool

The pattern intensity is (k)_5/(2hN²) ~ v² k^(−5/2)/(2b).
Plant z,A freely and d uniformly in B. With z translated to
zero the old list is 0,d,a,a+d,2a where a=A−z. The target
2a has exactly the indicated four doubles and one ABC with
probability 1−o(1). In fact the center colors have multiplicities
2,2,1 at 0,2a,4a. Adding each possible odd letter gives only
one target of multiplicity at least four, namely 2a from
0+2a and 2a+0. The ABC must use a,a+d,d. These tests compare
coefficients of a from zero to six and a binary offset.
The repeats are independent by distinct centers and strict
diagonal dominance. The relation gives defect one. The
fixed-plant test leaves degree 1+D.

We seek targets with four doubles and no constants. In a
fiber group the centers by color. Each group has exactly one
odd letter, distinct across groups. With probability tending
to one the only possible partners use six different fresh
positions in one of two ways.

* Two pairs of centers of colors U,V with odds y,w satisfying
  U+y=V+w. Count unordered pairs within each color and
  unordered sides. Call these pair targets.
* A triple of centers of color U (a core), with odd y, and
  a single center x with odd w satisfying U+y=2x+w.
  Call the ordered triple x,y,w a leaf of this core.

Here and below we may lose rare events of large multiplicity
when studying probabilities.

### Exhausting the other possibilities

First use fresh letters only. Draw directed edges from each
center to its odd letter. A cycle of length two forces collision.
For length three or four choose the first two letters, which
fix the target t, and force the rest by iteration of f(x)=t−2x.
Closure requires their difference killed by 3 or 5 respectively.
Indeed consecutive differences multiply by −2 and sum to zero.
The cost is O(k³/(Nl)+k⁴/(N² |5G|))=o(1).

In the acyclic case process groups in topological order so
that an odd letter is always new and centers may already
have occurred as odds. This order exists by ordering the
destinations along the directed paths (all incoming edges
are processed at once). For a group of size s≤3 define

    L_s = k^s/h^(s−1),     of orders k, √k, 1 respectively.

The first group costs O(k L_s) and later groups cost
O((k/N)L_s) when all centers are fresh. If a group has
an exposed center, replace L_s by (k/h)^j for j remaining
new centers, since its color is specified. This is strictly
smaller in order even for size three, since three exposed
centers would need at least three earlier groups. Thus
overlaps save a vanishing factor. For partitions 2+2, 3+1,
2+1+1 and 1+1+1+1 the all-fresh costs have orders
1,1,k^(−1/2),k^(−1). Four of one color anywhere cost
O(k⁴/h³)=o(1).

Now allow the five planted letters. Ignore fresh letters of
their colors, costing O(k/h), and extra arrivals at the
bounded list of old-only double targets by the fixed-plant
test. If both a planted center and a planted odd occur, a
fresh odd must then lie in a specified coset of 2G, costing
O(kh/N). With only planted centers among the old positions,
process a group of such centers first, at cost O(k) for its
fresh odd. This is a strict saving over k L_s since an old
group has at most two centers. Later old groups cost O(k/N)
each. No old center can be on a cycle in this case.

Finally allow only planted odds. With all odds planted,
choosing one center and matching the other three costs
O(k⁴/h³). Otherwise let f be the number of centers with
fresh odds. Process their groups first as above. The first
fresh odd must lie in a specified coset of 2G, saving h/N.
For f=1 the resulting cost is O(√k), with at least two
further fresh centers to solve at cost O((k/h)²). For f=2
one group costs O(1) with at least one further fresh center,
and two groups cost O(k^(−1/2)). For f=3 even the largest
cost, one group, is O(k^(−1/2)) after the coset test.
This finishes the exhaustion.

### Joint counting with shared cores

On the fresh sample the expected pair count, core count
and leaf count per fixed planted core tend respectively to

    (k)_6/(8 h² N) → α,    (k)_3/(6h²) → τ,    (k)_3/N → v.

Removing a bounded number of sites does not change these
limits. We show that pairs and cores form independent Poisson
counts, with independent Poisson(v) leaves for each core.
Each resulting target has an independent Poisson(u) ABC
degree, also independent of the planted exterior degree D.

For fixed nonnegative i,j and m_1,...,m_j, count ordered
lists of i distinct pairs and j distinct cores with m_r
distinct leaves on core r. The disjoint contribution, sharing
only the prescribed cores, tends to

    α^i τ^j v^(Σ m_r).

To verify the overlap bound first expose all cores, then
pairs, then leaves. At every step the expected extension
count given boundedly many old letters is O(1). Partial reuse
of positions beyond the designated core actually costs o(1).

* A partially old core costs O((k/h) or (k/h)²).
* For a pair, a center pair with two, one or no fresh letters
  costs O(√k), O(k/h) or O(1). With a fresh odd solve for
  it, paying k²/N for two fresh odds and k/N for one. Any
  partial reuse then saves a vanishing factor. With both
  odds fixed a fully fresh pair of centers saves another
  1/h by the uniform color equation. Without a fully fresh
  pair any new center costs k/h.
* A leaf with either odd fresh has a unit pivot. Partial
  reuse costs O(k²/N). With only its center fresh use k/h.

A wholly old step has bounded choices. To exclude it at the
first unintended overlap, consider a disjoint planting up to
that step. Its free uniform group variables are the anchors
of all center classes, a free odd y per equation and the
singleton center x per leaf. Other members of a class are
independent binary translates of its anchor. The companion
odd is w=y+2P−2Q, where P,Q are the two center representatives.
The five-letter source is kept separate here, since this
count takes place on the fresh sample only.

With probability 1−o(1), only formal identities in these
variables hold among the required old tests. A nonzero
coefficient of magnitude at most six gives a diverging image,
and an uncancelled independent binary translate costs h/N.
For the equation of a further pair or leaf reduce its formal
coefficients modulo two. The two odds must belong to the
same class of parity vectors. These classes are exactly the
center classes (including singletons) and the individual
pairs y,w. Different members of one center class have a
nonzero binary difference while doubling erases all binary
offsets. Thus only y,w are possible. Their difference specifies
both center classes including orientation up to simultaneous
exchange. For a pair these must both have size two, and for
a leaf the sizes must be three and one. Hence the step merely
duplicates an existing object. A wholly old core is likewise
impossible since its only possible triples were already listed.
This proves the factorial estimates, including overlaps, by
charging the first unintended step and using the bounded
extension bounds thereafter.

For marking, the same disjoint planting has different targets
(one free y per equation). At each target only the listed
doubles occur among the planted letters. Indeed the odd
must be y or w by parity and then the center class is fixed.
An ABC would need one such odd and two letters of another
common parity class. Two members of a center class leave
a nonzero binary offset. A second pair of odds introduces
twice a different free y. This also rules out constants by
the same doubled-center test. In these coefficient checks
one can first compare the free y coefficients, then compare
center coefficients after cancelling the single selected
odd. The independent five-letter plant causes no cross
equations by its uniform translation (coefficient of magnitude
one, two or three). Its target has only the prescribed old
rows. The fixed-plant test therefore gives independent degree
marks in each disjoint moment and full rank at the partners.
Dirty single candidates have expected count o(1) by the
one-object calculation. No conditioning on absence of other
objects is required.

For an explicit moment argument fix D=d and count only targets
marked 1+d. With the indicator of D=d, the disjoint moment
above gains a factor π_d π_{1+d}^(i+Σ m_r). To compute a
falling factorial moment of the total matched leaves, partition
its ordered positions by equal core and order the blocks by
first appearance. These are precisely the mixed moments of
a Poisson(τ) number of cores with independent Poisson(v π_{1+d})
matched counts per core, independent of Poisson(α π_{1+d})
matched pairs. The limiting sum has finite exponential moments,
so moments determine the law. Truncate D by tightness. This
proves the asserted W law, with total variation convergence
on the nonnegative integers.

## Adding the positive scores

A five-letter plant has no second copy on its own support
with probability 1−o(1). The two color pairs are forced, the
only remaining w is 2a in relative coordinates and w+z=2A
fixes the orientation and z. The alternative orientation
requires 3a to equal zero or d. A further pattern using fresh
letters costs o(1). Drop its equality of binary offsets and
use the pair costs above. A fresh w saves k/N, and with w
fixed a fully fresh first pair saves 1/h or a fully fresh
second pair saves 1/N from solving for z. If neither pair is
fully fresh any new center costs k/h. This bounds the expected
multiplicity lost by deleting all repeated plants. Under a
five-letter plant the old tripling colors are distinct with
probability 1−o(1) and no old color has four letters. Mixed
seeds or good blocks cost O(k/l+k/h), disjoint ones
O(1/l+λ). Thus its positive comparisons can be added once.

Under either scored good-block planting there is just one
good block with probability 1−o(1). Fresh or mixed seeds are
negligible by the same argument, and all old tripling colors
are distinct with probability tending to one. Together with
the block error estimate and the seed reduction this bounds
every overlap in probability. All planted tests discarded
collisions at their respective scales. The final conditioning
factor 1+O(1/k) leaves the equivalents unchanged. Inserting
the four intensities proves the law.

## Independent checks and limitations

Run `sh replay.sh` with a C++17 compiler. The sanitizer build
of [check.cpp](check.cpp) reproduces [check.txt](check.txt).

* The first table sums over core counts directly and tests
  the zero and one probabilities against the generating
  function to 1e−13. It uses d<40 and core counts below 80.
  The last column replaces M by its mean. At u=b=1 this
  gives 0.296305 versus the shared-core hit probability
  0.227094 under a five-letter plant.
* The second table counts unmarked targets with exactly four
  doubles and no constant in 4000 subset samples per group
  F₂^d × C_h with q=2^d. It groups the actual repeat sums
  by binary coordinate and cyclic residue, without generating
  a Poisson process. The comparison uses finite ratios
  v=k³/(qh), τ=k³/(6h²), α=3τv/4. Each measured column
  is followed by its asymptotic proxy. For k=256 the measured
  no-partner fraction is 0.151500 versus 0.070590. Convergence
  is slow. These groups test only the fresh partner process.
  Their tripling images can exceed the theorem range. The
  unmarked argument uses diverging images of the small
  multipliers, which also hold along these cyclic odd factors.

The result holds with b fixed and positive. It does not give
relative estimates as b grows. In particular the frequency
of matched four-double targets in that regime must be
compared again with the grid and six-letter sources of #8201.
