# A five-letter obstruction and the first visible grids

Choose a uniform k-subset of a finite abelian group G of order N.
Group its unordered triples with repetition by sum. A profile counts
triples on three, two and one letters (ABCs, doubles and constants).
Let X count unordered pairs of equal-profile fibers of different
rational multiplicity-row ranks. Write

    k ~ c N^(1/3),   u=c³/6>0,   h=|2G|,   l=|3G|,   hl≥N,
    π_j = Pr(Poisson(u)=j),   R = Σ_j π_j π_{j+1},
    S = u R k³/(6l³),   λ = binom(k,4)/(Nh²),   ρ = binom(k,4)/h³.

The inequality follows from G[3] lying in 2G. S is the sparse
tripling-seed hit rate. A seed is an ABC whose sum equals all
three constant sums. A good block is four letters of one double
color (same value of 2x) whose offsets from one of them sum to
zero. Its four constant targets each have a complementary ABC.

## Results

1. The two-source law of [#8200](https://github.com/isogeny-labs/crypto/pull/8200)
   holds uniformly for k^(3/2) ≪ l ≪ k^(11/6), where here both
   ≪ signs mean little-oh. In particular the 7/4 cutoff can be removed.
2. At l comparable to k^(11/6) and h comparable to k^(3/2)
   an additional source gives order k^(−5/2) hit probability
   **even excluding every seed and good block**. The two-source
   equivalent fails. We give matching order bounds, leaving the
   exact new coefficient open.
3. For h/k² → ∞ the seed-only equivalent Pr(X>0) ~ S and
   X → 1 in probability given a hit hold for k^(3/2) ≪ l ≪ k².
   At l comparable to k² and h/k² → ∞ the total probability
   is Θ(k^(−3)). The probability of a gap from an all-ABC
   grid is asymptotic to

       γ = (k)_9 / (72 N⁴),

   where the numerator is a falling factorial. Given a grid, writing X_grid for its own comparisons,
   X_grid/N converges in distribution to π_{6+D} for D Poisson(u).
   This identifies when grids first matter for the probability,
   without asserting that seeds and grids exhaust the boundary.
4. In all these regimes E X → (6u)³/72 · Σ_j π_j π_{j+6}.

For clarity, take four independent Poisson(u) degrees D_i.
Given them, draw Poisson(ρ) partner blocks independently, each
with four independent Poisson(u) degrees E_j. Let Y count all
equalities 1+D_i=E_j across partners, sharing D throughout.
Write F=Pr(Y>0). The two-source law is

    Pr(X>0) ~ S + λ F.

For bounded ρ the positive law is within o(1) in total variation
of a mixture of one gap and Y conditioned positive, with weights
proportional to S and λ F. For ρ→∞, conditional on a hit,
X/ρ converges in law to 4 Σ_i π_{1+D_i}. Here F is comparable
to min(1,ρ) since a single partner has fixed positive hit chance.

## Which repeat circuits can compete?

Use iid letters with the subset obtained by conditioning on
distinctness, of probability 1−O(1/k). Enforce cancellation
on witnesses. Take a minimal rational dependence in the
lower-rank fiber. It is connected, every letter occurs at least
twice and two rows share at most one occurrence. Repeats have
different centers and are independent by strict diagonal
dominance. Thus an ABC occurs. Exclude seeds and good-block
roots for now.

We use the affine-rank lemmas of
[#8200](https://github.com/isogeny-labs/crypto/pull/8200).
For a circuit with a repeat on s≥4 positions, the affine
ranks r_p of its rows modulo primes satisfy

    r_2 ≥ ceil(s/3),   r_p ≥ floor(s/2) for odd p,   r_3 ≥ 3.

At seven sites r_3≥4 and at nine r_2≥4. A bounded pattern
with all ranks at least A and r_3≥C≥A costs

    O(k^s N^(−A) (l/N)^(C−A)).

The first A Smith factors of the differences are one and
the next C−A act injectively on G[3]. We sharpen the binary
cases where the bound loses most.

### One or two redundant incidences

Modulo two every repeat is its odd singleton. All positions
are covered since a center cannot double twice. Start a binary
affine basis with as many different singletons as possible
(they are affinely independent). Write r=r_2.

At s=3r the basis must have one singleton z and r ABCs,
with one redundant incidence. No further ABC or singleton
residue can occur. An odd xor of three or more basis elements
has weight at least five. For r≥3 an isolated ABC exists,
disjoint from all other basis supports. All its positions
must double to z, forcing a good block by 2A=2B=2C and
z=B+C−A. At six letters the only remaining case has two
ABCs sharing one letter and z external. The four private
letters double to z. Choose the first three of them with
equal doubles, force the fourth by equality of the two pair
sums, choose z and force the shared letter. This costs

    O(k⁶/(h²N²)) = O(1/h²).

At s=3r−1 for s=5,8,11 there are at most two singleton
residues. With two, all basis supports are disjoint. With
one there are two redundant incidences. The binary search
below verifies in both cases that no new compatible ABC
or singleton residue occurs. In fact three ABCs xor to weight
at least five here, and two ABCs xor z can reach weight three
only by retaining a pair from one ABC, violating cancellation.

With just z, it cannot lie on an ABC. Otherwise at least one
of the other two positions on that ABC is private (only one
overlap remains), and doubling it to z violates cancellation.
For five letters we now have an isolated ABC or two ABCs
sharing two letters, both excluded. For eight or eleven there
are at least 3r−4 private ABC positions. Their doubles to z
have ternary affine rank at least 3r−5. A shared ABC letter
adds at least one dimension. With two singleton residues all
3(r−1) ABC positions are double centers pointing to one of
those two singleton positions, so their ternary affine rank
is at least 3r−4. Thus at eight and eleven we may take
C≥5 and C≥6 respectively when the binary bound is tight.

### Five letters with two singleton residues

The ABC positions must all double. They cannot all point to
the same letter. Write the three rows AAz, BBz and CCw.
Then, for d=B−A,

    2d=0,   C=z+d,   w=2A−z,   2C=2z.

Hence zzw is also present. There is a genuine relation

    2 ABC + zzw = AAz + BBz + CCw

as multiplicity vectors. Choosing A,B with equal doubles,
then z and forcing C,w costs O(k⁵/(hN²))=O(1/(kh)).
This term will determine the new obstruction.

### Summing the bounds

For l=O(k^(11/6)) all remaining bounded repeat patterns
cost O(k^(−5/2)) in total. For l=O(k²) they cost O(k^(−3)).
Here the two explicit costs 1/h² and 1/(kh) are kept separate.
To verify, use the following lower bounds, with baseline
A=ceil(s/3), C=max(3,floor(s/2),A).

| s | change to baseline |
|---|---|
| 5, binary rank above two | A=3 by the argument below |
| 6 | A=3 |
| 7 | C=4 |
| 8 | (A,C)=(3,5) or (4,4) |
| 9 | A=4 |
| 11 | (A,C)=(4,6) or (5,5) |
| 12,15,18,21 and larger multiples of three | increase A by one |

At five every odd rank is at least three. For a putative
three-row affine basis at an odd prime other than three,
two repeats can be chosen first whenever present, since they
are distinct. Counting private letters requires at least
seven incidences. Thus both must be doubles, with the ABC
between them in a path (one private site per row, two shared
sites). A new row using all three coefficients would have
to be an ABC with both shared coordinates cancelled. Its
middle private coefficient must be one. For an endpoint
double to yield private value one and cancel the adjacent
middle value, either 2=−1 or 1/2=−1 in the field, impossible.
Using just two rows needs a consecutive end pair by the cut
size. The middle ABC then contributes two ones, forcing
the other coefficient zero by affinity. With just one repeat
a circuit needs at least four ABCs unless the repeat is a
constant and the opposite side has only one row. That last
case would need three constants to cover the ABC. Four ABCs
are impossible on five letters by pair counting. Thus A=3
in the first line too.

For each line substitute s−3A−δ(C−A) with δ=7/6 or 1.
The unchanged bounds from s=16 onwards already suffice with
the indicated multiple-of-three improvement. Increasing s by
six decreases the baseline exponent by δ. For s≥78 grow a
connected prefix from an ABC until reaching 78 or 79 sites.
After O(k³) initial choices at least 38 fresh touching rows
cost O(k²/N+k/h) each, which is O(k^(−1/6)) in the first
range and O(1/k) in the large-h range. This covers unbounded
patterns too.

## Transfer of the sparse law

The seed calculation in #8200 works throughout l=O(k²),
k^(3/2)=o(l), k=o(h). A given seed has probability 1/(Nl).
After planting it, a population match requires a second bin
of size at least three among l tripling colors. The first
matching moment is asymptotic to R k³/(6l²), the second
factorial moment is O((k³/l²)²). The conditioning argument
uses just k/h+l/N+k²/N=o(1) to discard dirty matches, charging
a dirty root only together with a population match. Multiple
seeds cost O(1/l²)=o(S). Thus positive seed comparisons give
one gap at rate S with relative o(1) error.

For the uniform extension let H=k^(2/5) l^(3/5) and
T=S+λ min(1,ρ). Both 1/h² and 1/(kh) are o(T).
For h≤O(k^(4/3)) compare with λ. Otherwise compare with
λρ up to H and S above H. The worst ratio for 1/(kh)
at H is O(H⁴/k⁶)=o(1). The O(k^(−5/2)) remainder is o(S).
The good-block argument in #8200 has error

    O(λ (k/h + k/l + 1/k)).

When ρ stays bounded below this is o(λ). Otherwise dividing
by T gives the same worst-case test at H, with orders
H²/k³, H³/(k³l), H³/k⁵, all o(1) for l=o(k^(11/6)).
The disjoint partner factorial moments there require k/h=o(1)
and h/N=o(1) whenever blocks matter, both still true since
then h=O(H+k^(4/3)). The four planted degrees are shared by
all partners, giving exactly the law stated above.

For h/k²→∞ simply discard all good blocks at cost O(λ)=o(k^(−3)).
Then the remaining nonseed probability is O(k^(−3)), including
all-ABC circuits by [#8196](https://github.com/isogeny-labs/crypto/pull/8196).
This proves the large-h claims below the boundary and the upper
bound at it.

For means, seeds and good roots have at most k partners each,
giving O(k/l+kλ)=o(1). The remaining repeat witnesses have at
most k² partners, giving o(1) by the estimates above, including
k/h=o(1) for the five-letter term. All-ABC circuits in profiles
with repeats cost O(k² k^(−3)). In repeat-free profiles the
nongrid cost is O(N k^(−4)) by the unit ranks and ternary
nine-site test of [#8198](https://github.com/isogeny-labs/crypto/pull/8198),
since k⁹ N^(−4) l/N=O(k^(−4)). The grid calculation below
therefore supplies the entire limiting mean.

## Why the endpoint really changes

Suppose h is comparable to k^(3/2) and l to k^(11/6).
These sizes occur, for example, with elementary factors of
orders 2^(9t), 3^floor(7t/log₂3), 5^floor(2t/log₂5) and k
comparable to 2^(6t). We show that a five-letter hit without
any seed or good block has probability Θ(k^(−5/2)).
The upper bound follows from the witness estimates.

Plant the five-letter pattern and a disjoint partner built
from two pairs of centers P,P' and Q,Q' with equal doubles
within each pair, together with odd letters r and
w'=2P+r−2Q. Thus the partner has four doubles at 2P+r.
The expected number of ordered labeled plantings is

    (k)_11 / (h³ N³)  of order k^(−5/2).

For the first pattern take independent uniform z,A and
uniform d in G[2]. The letters relative to z are
0,d,a,a+d,2a with a=A−z and target relative to 3z equal
to 2a. For the partner take independent uniform P,Q,r and
two independent binary offsets. With probability 1−o(1)
these eleven letters are distinct, have distinct tripling
colors, and their only repeated double colors are the four
specified pairs. Indeed a nonzero binary offset costs no
collision, and a zero offset has probability h/N. Differences
of distinct underlying expressions use a free unit or a
coefficient two, with the latter still injective on G[3].
For tripling applied to twice a free letter use
|6G|≥hl/N: the kernels of 2 and 3 have coprime orders.
For doubling twice use |4G|≥N/l.

The only old rows at the first target are ABC and the four
doubles. In the relative list the a-coefficients must sum to
two. Either take both middle letters and d, or a repeated
middle letter and zero, or 2a and two identical bottom
letters. At the second target the independent coefficients
of P,Q,r require exactly one odd letter and two letters from
its designated pair, identical by the offset condition.
Any unintended coefficient equation has probability o(1).
Explicitly the first target's nonzero a discrepancy is of
magnitude at most four. In the second target a wrong number
of odd letters gives an r discrepancy of magnitude one or
two, and with one odd letter a wrong center choice leaves
a discrepancy of one or two. Mixed rows use an independent
translation of one plant with coefficient one, two or three.
All these pivots have diverging image. The first fiber has
defect one by the displayed relation and independence of its
four repeats. The partner repeats are independent.

Exterior ABC degrees at the two different targets converge
jointly to independent Poisson(u) variables by the intersecting
triple bound O(k⁵/N²) and the dependency-neighborhood Poisson
estimate. Collisions, extra constants, mixed rows, doubles and
intersections cost O(k²/N+k/h+k/l). Clean degree matching
therefore has limiting probability R>0. There is no old seed
or good block, mixed ones require another old tripling or
doubling color, and fresh ones cost O(1/l+λ). We may thus
count only successful plantings with neither source anywhere.

### Multiplicity control

Condition on any fixed eleven distinct planted values before
testing success. A second five-letter or partner pattern has
bounded conditional expected count, even allowing overlap.
Here are the details. Both templates use two equal-double
pairs. If a pair has two, one or zero fresh indices, its
cost before other tests is respectively O(k²/h), O(k/h)
or O(1). All bounds include choices of the bounded old indices.

* For a second partner pattern with any fresh odd letter,
  solve at that unit, costing at most O(k²/N) times the
  pair costs. With both odds fixed and a fully fresh pair,
  its double color is uniform on 2G, so matching saves 1/h.
  With no fully fresh pair the crude costs suffice.
* For another five-letter pattern the two pairs are
  (A,B),(z,C), with constraint w=2A−z. Drop the offset
  equality B−A=C−z for this upper bound. A fresh w costs
  O(k/N). With w fixed a fully fresh first pair saves 1/h.
  If only the second pair is fully fresh its z is uniform
  and saves 1/N. Again all products are bounded.

To count a second joint planting expose its five-letter part
first and then use the partner bound with at most sixteen fixed
values. This gives second moment O(k^(−5/2)) for the successful
count. Cauchy–Schwarz proves the lower bound.

The established sources still supply at least
S+λρ Pr(J>0)+o(k^(−5/2)), where J is the score against one
partner. For seeds this follows from the population calculation.
For blocks count just disjoint pairs of a good and an ordinary
block. Their intensity is asymptotic to λρ. Under that planting
the eight targets are clean with probability 1−o(1) by the
fixed-pair argument in #8200. Another four-set of equal doubles
requires a fresh old color or a fresh four-set, costing
O(k/h+ρ). Simultaneous seeds cost O(k/l+1/l). Thus positive
pairs count once to first order and do not overlap the seed
term to first order. This lower bound uses no discard of
unpaired dirty blocks. Adding the disjoint five-letter event
strictly separates the actual probability from the old equivalent.
The total upper bound is O(k^(−5/2)) by the same witness
bounds and the block error estimate at equality.

## A grid is typically unique when present

A grid is a 3 by 3 array of nine distinct indices whose three
row sums and three column sums all coincide. Forget the order
within the two parallel classes and allow transposition. Its
target and upper left four values are free, giving cost N^(−4)
per placement and iid intensity γ.

Plant one grid. For a second placement with f fresh positions,
restrict its difference matrix to the fresh columns. At every
prime these columns have rank at least one for f=1, at least
two for 2≤f≤5 and four for f≥6. Indeed the full difference
space consists of arrays a_i+b_j with Σa_i+Σb_j=0, of
dimension four. Two coordinates can be specified freely:
for two in the same row choose their column parameters and
adjust an unused row, likewise for a shared column, and for
different rows and columns adjust the unused row. A nonzero
array supported on at most three cells must be constant on
one line and zero elsewhere. Two different rows differ
everywhere, leaving a zero row if support is at most three,
so all rows are constant. Identical rows give the column
case. A single line violates the parameter sum constraint.
Thus projection deleting at most three cells preserves rank.
The corresponding unit Smith factors give conditional cost
O(k^f/N^rank)=o(1) in each case.

For f=0 the ternary certificate below gives a new independent
difference unless the grids coincide. Since the five free
parameters parametrize the full solution space also modulo
three, the extra equation has probability at most l/N.
This proves that another grid costs o(1) conditionally.

Under planting, collisions and extra old rows at the target
cost O(l/N). Indeed letter differences are outside the
difference space, and the ternary affine line span contains
no further triple residues by the same support argument
(the zero residue has parameter sum zero, while affine sums
of lines have parameter sum one). Mixed rows and fresh
repeats cost O(k²/N+k/h+k/l). The exterior ABCs are disjoint
with probability 1−O(1/k). There is one rank loss, from
summing rows versus columns. For one or two independent
uniform partner targets, old letters occur with probability
O(k²/N), and repeats and intersections are negligible.
Exterior ABC counts at all these targets converge jointly
to independent Poisson(u) variables by private pivots and
the same neighborhood argument. Conditioning on a fixed
exterior grid degree d, the first two partner moments
therefore give X_grid/N → π_{6+d} in probability, since
clean partners have full rank. Truncate the tight degree
to obtain the claimed distribution. This positive limit
and uniqueness show that a grid gap occurs at rate γ.
Since X_grid/N≤1, integration gives the claimed mean after
multiplying by Nγ. Grids with repeat profiles and nongrid
comparisons were already bounded separately.

At l comparable to k² this leaves room for other sources.
For example, translate A to zero, put B=t, C=x, D=t−x,
E=t−2x and F=−E. The equal-sum rows satisfy

    2 ACD + BEF = AAB + CCE + DDF.

This six-letter family costs N^(−3) per assignment of
indices by the three free letters including the translation.
Its expected number is of order k^(−3) in groups with
generic distinct values (for example products of elementary
ternary and large prime factors with both orders diverging).
The calculation alone gives no probability of finding an
equal-profile partner. We leave the full boundary law open.

## Native certificates

Run `sh replay.sh`. The undefined-behavior sanitizer build
of [check.cpp](check.cpp) reproduces [check.txt](check.txt).

* Start at one or two singleton residues and append ABCs
  naming fresh letters consecutively, allowing disconnected
  additions. For every covering history test every odd xor
  of at least three rows for weight at most three and
  cancellation against the basis. None passes.
* Enumerate all 9!/72 second grids on the same support by
  placing zero first, sorting the other first-row and
  first-column entries separately and breaking transpose
  symmetry. Test each new line minus its own first line
  for additive row-plus-column form and zero diagonal sum
  modulo three. The diagonal sum equals the parameter sum.
  Exactly one grid passes.
* Direct enumeration in cyclic groups of orders 202 and
  101 verifies the two example profiles (1,4,0) and (2,3,0).
