# The finite partner law for six-letter triple gaps

Let G be finite abelian of order N. From a uniform k-subset form
all unordered triples with repetition, grouped by sum. A profile
counts triples on three, two and one letters (ABCs, doubles and
constants). X counts unordered pairs of equal-profile fibers
with different rational ranks of their multiplicity rows.
Following [#8204](https://github.com/isogeny-labs/crypto/pull/8204)
we take

    k ~ c N^(1/3),   v=c³,   u=v/6,   c>0,
    h=|2G|,    k^(5/3)=o(h),
    l=|3G|,    k^(3/2)=o(l),   l=o(N).

This includes odd orders (h=N). Put π_j=Pr(Poisson(u)=j),
R=Σ_{j≥0} π_j π_{j+1}, and

    S=u R k³/(6l³),     η=v³/(6k³),     γ=v⁴/(72k³),
    m=k²/h,             β=v²/6.

## Results

For m→d finite, including zero, take independent D of law
Poisson(u) and M of law Poisson(d/2). Define

    Z | D,M ~ Poisson(π_{2+D} (β+v M)).
    q_d = Pr(Z>0)
        = 1 − Σ_j π_j exp(−β π_{2+j} + (d/2)(exp(−v π_{2+j})−1)).

Then

    Pr(X>0) ~ S + η q_d + γ.

Conditional on a hit the following components have the given
weights after normalization, up to o(1). Use each law on
components of nonvanishing relative weight.

| Source | Weight | Conditional size |
|---|---|---|
| Seed | S | X tends to one |
| Six-letter circuit | η q_d | X tends in law to Z conditioned positive |
| Grid | γ | X/N tends in law to π_{6+D} |

The two finite count limits hold in total variation. The grid
component can be separated by any threshold going to infinity
and o(N). When m→∞ use q_∞=1 and replace the middle law by

    X/m ⇒ (v/2) π_{2+D}.

Here the three scales are 1, m and N. These statements also
give subsequential results for oscillating m. Throughout,

    E X → (v³/72) Σ_j π_j π_{6+j}.

At l ~ a k² with a>0 the three weights are comparable.
For l/k²→∞ the seed term disappears to first order. The only
remaining leading sources are the six-letter circuit and the
grid. In particular the entire six-letter partner rate at
odd orders is β before degree matching. At h ~ b k², replacing
M by its mean would discard the correlations created by one
pair of equal double colors.

## Estimates used throughout

Work with iid uniform letters, enforcing cancellation on counted
witnesses. Conditioning on distinctness costs a relative O(1/k).
Two rows of a fiber share at most one occurrence. The color of
a center x is 2x. Write B=G[2]. Every fixed nonzero multiple
through magnitude six has diverging image: use G[3] for
multipliers prime to three, l for three, and |6G|=hl/N for
six. In particular |4G|≥h²/N by restricting doubling to 2G.
We do not assume |B| diverges.

Under bounded planting, ABC degrees from the remaining letters
at fixed different targets converge jointly to independent
Poisson(u) variables. Private pivots give overlap cost
O(k⁵/N²), also bounding the dependency-neighborhood Poisson
process error (Arratia, Goldstein and Gordon, Theorem 2).
Mixed ABCs, fresh repeats, collisions and intersecting arrivals
cost O(k²/N+k/h+k/l). The estimates are uniform after checking
the old rows and collisions separately. At a clean target
disjoint exterior ABCs contribute their full number to rank.

A seed is an ABC summing to the three corresponding constant
sums. The proof of [#8201](https://github.com/isogeny-labs/crypto/pull/8201)
gives rate S with a single gap, with o(S) error. To check
the extended range, planting costs 1/(Nl), with internal
collision probability O(l/N). The other tripling colors
must supply a second bin of size at least three. The first
matching moment given a plant is asymptotic to R k³/(6l²)
and the second factorial moment is O((k³/l²)²). The
conditional argument there uses just k³/l²→0 and
k²/N+k/h+l/N=o(1), charging dirty roots only together
with a matching population. Multiple seeds cost O(1/l²)=o(S).

We next bound errors by o(T), where T=S+k^(−3). The distinction
between a witness and a matched fiber matters in these bounds.

## Suppressing exceptional small patterns

### Constant roots

A good block consists of four letters of one color whose
binary offsets sum to zero. Its intensity is O(k/h²).
The cyclic four-set of #8204, a translate of 0,a,2a,−a with
a of order four, costs O(k⁴/(N² |4G|))=O(k/h²) as well.
In either configuration all four old roots have one constant,
three doubles and one ABC, with equal defect one. The repeats
span all four columns (distinct centers). Internal comparisons
cannot give a gap unless some root is dirty. Under either
planting keep a uniform translation and impose old distinctness.
Root failures cost O(k²/N+k/h+k/l).

An outside constant target with three doubles requires a
four-set of one color or a double 2x+y=3r with y different
from the root r. A fresh four-set costs O(k⁴/h³), and using
old colors costs O(k/h). If the off-root double touches an
old site the bound is O(k²/N+k/l) by a unit pivot, the
coprime coefficients 2,3 or fixing 3r. Otherwise its summed
cost is O(k³/N). Given it, a further double involving the
original plant but no further fresh position costs
O(1/h+1/N+1/l) by the independent translation. On x,y,r
alone at most one further double is possible, since x is
used and r centers the constant. Thus one needs another
fresh position, costing O(k/h+k²/N). This argument does
not charge a four-torsion coincidence by itself. Multiplying
all bounds by O(k/h²) gives o(T), using k²/(h²l)=o(S)
for l≤k² and o(k^(−3)) for l≥k².

### Five sites

The exceptional five letters of #8201 are, after translation,
0,d,a,a+d,2a with d uniform on B and a uniform in G.
Their intensity is O(1/(kh)). For k²=o(h) this alone
suffices. Take h=O(k²) on the remaining subsequences.
A partner requires at least four doubles since the source
already has four. We show its probability under this planting
is o(h/k²).

Old triple sums have form ja plus a binary offset, 0≤j≤6.
At the source only discrepancies through four occur. Outside
it any possible coincidence of four old doubles is ruled
out up to O(h/N+N/h²+1/l+1/h): list the center colors
0,2a,4a of multiplicities 2,2,1 and add each odd letter.
Discrepancy six involves only the constant on 2a at the
upper end, and discrepancy five among doubles can only join
a single double at coefficient zero to a single double at
five. Equivalently, on a discrepancy five the coefficients
reduce modulo five, with offsets 0,d distinct unless d=0.
For 5a=d the offset is exchanged between the two ends.
Simultaneous discrepancies five and six force a smaller one.
Thus the source is the only old four-double target. Fresh
old-color letters and extra arrivals at old-only targets
cost O(k²/N+k/h+k/l). All these errors are o(h/k²).

Here are explicit bounds for the other targets, extending
the four-double exhaustion of
[#8204](https://github.com/isogeny-labs/crypto/pull/8204).
Discard fresh triples of equal color at cost O(k³/h²).
Group the four centers by their odd letters. A directed
cycle from centers to odds has length at least three, and
on fresh sites costs O(k³/(Nl)+k⁴/N²) by forcing the
successive letters at the common sum (length three requires
the initial difference killed by three). Otherwise order
groups topologically so each odd is new. Put A_1=k and
A_2=k²/h. A group of size j costs O(k A_j) first and
O(k A_j/N) later. An exposed center replaces A_j by
at most a constant since remaining centers have prescribed
color. These rules give O(k³/h²+k/h+1/k) for fresh
configurations, also covering old centers only by starting
with an old group of cost O(k).

If both old centers and old odds occur in separate groups,
a fresh odd for an old center must be in a specified coset
of 2G. Its cost O(kh/N) is followed by O(k/h) for a center
pointing to an old odd, or O(k/N) overall if that center
is the fresh odd itself. With only old odds among old
positions, all odds old costs O(k⁴/h³). Otherwise process
the f centers with fresh odds first, paying h/N on the
first odd. At f=1 two more centers are new, giving
O(k²(h/N)(k/h)²). At f=2 one pair gives O(k A_2(h/N)(k/h)).
Two singleton groups give O(k³ h/N²) even before the last
centers. At f=3 the two possibilities cost O(k³ A_2 h/N²)
and O(k⁶ h/N³). No cycle through an old site occurs in
these one-sided cases. All costs are o(h/k²) since
h/k^(5/3) diverges. This proves the desired suppression.

## A rank bound that works beyond l of order k²

We give the details because the old factor l/N may now vanish
arbitrarily slowly. Select a minimal rational dependence in
the lower-rank fiber. It is connected by intersections, each
letter occurs at least twice, and repeats have distinct centers
and are independent by strict diagonal dominance. Thus it
contains an ABC. Write s for support size and r_p for affine
row rank modulo p. For a repeat circuit outside seeds and good
roots use the private-site lemmas of #8201 and #8204:

* Every odd rank is at least floor(s/2). Binary rank r=r_2
  is at least ceil(s/3), with strict inequality at multiples
  of three from nine onward.
* At six letters the binary rank-two exception costs O(1/h²).
  At five the remaining cases have three unit Smith factors.
  At four and seven the only exception to the small bounds
  is the cyclic four-set already treated. More explicitly,
  at seven there are three units and the fourth Smith factor
  divides two, giving O(k⁷/(N³ h)).
* At nine letters a repeat circuit has r_3≥5. At six with
  constants the ternary rank must be at least four.

These are incidence, cancellation and finite rank statements
independent of h,l. For unbounded supports grow a connected
prefix from an ABC introducing fresh sites until 30 or 31.
At least 14 additions after O(k³) choices each cost
O(k²/N+k/h) by solving at a fresh coordinate. The resulting
bound is o(k^(−3)).

### Several divided differences at once

Let every odd rank be at least q, initially floor(s/2).
If r≥q we have q unit factors in the differences. Otherwise
take a binary affine basis of r+1 rows containing all t odd
singleton residues of repeats. It covers the support because
no center doubles twice. Among the ABC basis rows let j_i
count private positions, seen only in that basis row.
If j_i≥2, all these positions must be double centers. Their
binary coordinates agree in every row. Any further visible
occurrence would violate cancellation.

Project onto each such private set modulo its all-ones
vector, taking the direct sum over sets. The binary difference
space maps to zero. The private coordinate vectors span the
quotient of dimension

    P = Σ_i max(0,j_i−1) ≥ 2s−4(r+1)+2t.

Indeed the total number of private sites is at least
2s−3(r+1)+2t by incidence counting, and at most r+1
are lost by removing the first private site per basis row.
The vectors e_i−e_j for centers pointing to the same odd
have projected span of dimension at least P−t: identifying
all centers with each given odd leaves at most t generators.
For d=floor(s/2)−r>0 we have P−t≥4d−3≥d.

For each new binary direction its double is an actual row
difference. Appending d such doubled vectors to r differences
independent modulo two gives an (r+d)-minor of valuation d
by multilinearity. Since all odd ranks reach r+d, the
first r factors are one and the next d are exactly two.
Thus the pattern costs at most

    O(k^s N^(−r) h^(−d)).

This also works with larger q whenever P−t≥q−r. In particular
at 8 and 11 positions with r=3 and 4 respectively use q=5
and 6. To see the improvement, recall the binary deficit-two
test in #8201: there are one or two singleton residues,
no further ABCs, and with one singleton it is external.
With two, all basis supports are disjoint and 3(r−1)
private positions are centers. Their doubles alone have odd
affine rank at least 3r−4, by the center columns. Here
P−t=2(r−1)−2≥2. With one, at least 3r−4 private ABC
positions double to that odd. A shared letter raises the
odd rank by one beyond the affine rank of those doubles.
At eleven P≥4 suffices. At eight, P≥2 and if P=2 the
private counts must be 2,2,1 up to permutation: five private
positions with all three rows represented, or 3,1,1 with
an isolated ABC, already excluded. The remaining single
private position also doubles to the same odd, and maps to
zero, so differences generate the full dimension two.

At eight and eleven with higher binary rank the floor bound
suffices. Elsewhere for 10≤s≤29 substituting the binary
lower bounds into s−3r−(5/3)(floor(s/2)−r) gives less than
−3 outside eleven (cap r at floor(s/2)). At nine the four
units and extra ternary pivot cost O(k⁹ N^(−4) l/N).
Thus all these errors are o(k^(−3)).

### The collision that replaces a binary kernel estimate

At six positions we need only consider three unit factors
and r_3=3, since a fourth ternary pivot gains l/N. The
enumeration in [check.cpp](check.cpp) rechecks the six-site
test of #8204, now classifying **all** survivors instead
of discarding those with higher binary rank. There are just
two types up to relabeling.

1. For 34 histories the equal rows are AAB, ACD, AEF, BCE,
   CCF and DDE. Translate A to zero and put B=t,C=x.
   Then D=t−x, E=−x and F=t+x. The last two sums require
   3x=0 and 2t−3x=t. Hence B=A, impossible in every group.
2. For 16 histories choose three centers x_i freely, put
   t=Σ x_i and y_i=t−2x_i. The rows are the three doubles
   with odd letters y_i and the two ABCs on centers and odds.
   Twice the center ABC plus the odd ABC equals the sum of
   the doubles. The other four rows after removing the odd
   ABC are independent by the odd columns.

The second type has intensity (k)_6/(6N³) ~ η. Its six forms
are e_i and 1−2e_i in the free centers. As in #8204, comparing
coefficients through six gives just one old target with three
doubles and exactly the indicated two ABCs there. All old
tripling and doubling colors are distinct with probability
1−o(1). The fixed planting estimate gives defect one and
degree 2+D.

## Matching the six-letter fiber

Fix such a planting. At a fresh target with three doubles
and no constants, a triple of centers of one color occurs
anywhere with probability O(k³/h²)=o(1). We may also discard
fresh letters of old colors and any extra arrivals at the
bounded list of old-only double targets. The remaining
possibilities are as follows.

* A pair of equal-color centers P,Q with a singleton x has
  odds y,w satisfying 2P+y=2x+w. For each pair count
  ordered leaves (x,y,w).
* Three singleton centers x_i have distinct odds y_i with
  2x_i+y_i=t for one common t. Here the centers are unordered
  and the odds are attached to them.

In either description the generic template has all positions
distinct and fresh. We justify this reduction and the joint
laws below.

### Paths, repeated roles and the fixed old sites

For singleton centers, the arrows center to odd give disjoint
paths or a directed three-cycle since in- and out-degrees are
at most one. A two-cycle violates cancellation. Fresh cycles
cost O(k³/(Nl)). A cycle meeting an old position fixes its
other two letters from one old and one new value with a
tripling constraint, costing O(k²/(Nl)) if the other two
are fresh. An old-only edge was already treated.

With all sites fresh a path overlap costs o(1) in total.
Start with one edge at cost O(k²). Subsequent disjoint
edges cost O(k²/N) and continuing a path forward costs
O(k/N). With old sites on paths, if two are on the same
path at distance two, t is fixed by
f²(a)=4a−t for f(a)=t−2a, hence the intervening letter
costs O(k/N). At distance three, 3t is fixed by
f³(a)=3t−8a. Choosing a fresh successor costs O(k/l)
and already suffices. Otherwise each path has at most
one old position. Start at an incident edge for O(k)
choices. The two remaining edges cost at most
O(k²/N+k/h) each by growing from known positions or
starting another path. This gives o(1) even at the lower
end of our h range.

In the pair case the pair itself is fresh. Conditional on
its values, any use of old or pair positions among x,y,w
costs O(k²/N+k/h) if at least one position remains fresh.
Indeed x cannot equal either pair center, y cannot be
one of them, w cannot equal x, and y=w is excluded.
If x=y, the equation is 2P=x+w, giving O(k²/N) with
both fresh, or O(k/N) with one fresh. When both are old
or pair letters, and more generally for wholly exposed
leaves, the independent pair anchor has coefficient
one, two or three since x,y are outside the pair.
The cost is o(1). These per-pair errors give o(1) when
m is bounded and o(m) in expected candidate count when
m diverges. For h/k²→∞ there are no pairs with high
probability by Markov's inequality.

### Joint factorial moments at a finite pool size

Suppose m→d finite. If d=0 omit the pairs entirely.
Otherwise |B| diverges, so a prescribed pair with a uniform
binary offset has negligible collision probability.

Count ordered lists of i distinct singleton templates and
j distinct pairs, with n_r distinct ordered leaves at pair r.
Use only fresh positions. The contribution on disjoint
positions, sharing just the prescribed pairs, tends to

    β^i (d/2)^j v^(Σ n_r).

Indeed each singleton template costs N^(−2) with six
positions divided by 3!, a pair costs 1/h with two
positions divided by two, and each leaf costs 1/N with
three positions. The six original positions affect none
of these equivalents.

To bound overlaps, expose the pairs first, then singleton
templates, then leaves. Given boundedly many previous
values every extension costs O(1) in expectation. A partially
old pair costs O(k/h). For a singleton template with an
old-only edge, its target is fixed and any edge using new
letters costs O(k²/N+k/h). With no old-only edge but at
least one mixed edge, start there at cost O(k), and each
of the other two costs O(k²/N+k/h). This is o(1) here.
A partially exposed leaf costs O(k²/N+k/h). These bounds
use distinct positions within each template. Arbitrary
fully exposed extensions have boundedly many choices.

It remains to show that a wholly exposed new object cannot
be the first unintended overlap on a generic disjoint
planting. Use independent free variables for the centers
(one anchor per pair) and a fresh target variable t for
each singleton template or leaf. Its odd letters are
t−2x for the respective center representatives x. A second
member of a pair differs from the first by a binary offset.
All formal comparisons below have coefficients of magnitude
at most six. Distinct free expressions agree with probability
o(1), and binary offsets are used only when |B| diverges.

Consider two doubles of equal sum with different odds. On
reducing the **integer coefficient vectors** modulo two, the
odds must have the same parity vector. They are either two
members of a center pair or two odds of one prescribed
target. The first possibility leaves a nonzero binary
difference after the center terms are doubled. In the second
case the two proposed centers must have difference equal
formally to the difference of the prescribed representatives.
Indeed this follows by subtracting the equations and dividing
the formal coefficients by two. A center and an odd cannot
have this difference by the target variables. Two odds would
need the same target and then have even difference coefficients,
whereas the prescribed difference has two unit entries. Thus
the centers are exactly the prescribed classes, in the
prescribed order. All three singleton edges must then come
from one singleton template, and a leaf using a pair must be
the already listed leaf. A pair itself is forced by its
color. This proves the assertion. Charging the first unintended
overlap and using bounded subsequent extensions proves the
moment formula even with overlap allowed.

For the degree marks, only the prescribed doubles occur at
each target. Indeed an odd in a double at t must have parity
vector t and hence be one of its listed odds. An ABC there
would require exactly one such odd and two centers of the
same class by the target coefficients and parity. The two
different pair members leave their binary offset. Constants
are also excluded. The independent translation of the
original plant excludes cross equations. Thus partners are
clean and of full rank by the fixed planting estimate.
The expected number of dirty candidates is o(1) by the
single-template calculation. At clean targets the templates
are unique because the three repeats identify their centers
and odds.

For fixed source exterior degree D=e, marking a matched
template contributes π_{2+e}. More precisely the disjoint
moments with the indicator of D=e gain the factor

    π_e π_{2+e}^(i+Σ n_r).

To count a falling factorial moment of matched leaves,
partition the ordered slots by their equal pair and order
the blocks by first appearance. The moment formula gives
the mixed moments of independent Poisson(β π_{2+e})
singleton matches and a Poisson(d/2) number of pairs
each with independent Poisson(v π_{2+e}) matched leaves.
These variables have finite exponential moments, so the
moments identify the law. Truncating D by tightness gives
Z as stated. Discrete convergence here is in total variation.
In particular the random pair count is shared even after
conditioning on the source degree.

### Many pairs

For m→∞ the singleton templates have bounded expectation.
Generic pair templates have expectation asymptotic to vm/2.
Their disjoint second factorial moment is asymptotic to
(vm/2)². After planting one template another sharing any
of its positions costs o(m): a fully old pair has O(1)
leaves in expectation, a partly old pair costs O(k/h),
and for a disjoint pair a leaf using an old position costs
o(1) as above. For fully exposed leaf positions in this last
case, the independent new pair anchor supplies the pivot.
The marked first two moments given D=e thus concentrate
after division by m at (v/2) π_{2+e}. Dirty candidates
cost o(m) in expectation. This proves the diverging-pool
law and a match with probability tending to one.

## Grids and simultaneous sources

The grid argument of #8201 applies with l=o(N).
A 3 by 3 equal-sum grid has (k)_9/72 placements and cost
N^(−4) since the target and upper left four entries are
free. The nongrid nine-site remainder costs O(k⁹ N^(−4) l/N)
by the extra ternary pivot. Other nongrid all-ABC circuits
cost O(k^(−4)) by the universal unit-factor bound of
[#8196](https://github.com/isogeny-labs/crypto/pull/8196).
Old grid accidents and another grid on the same support
cost O(l/N) by the ternary span tests of #8201. On a
different support its fresh columns have unit rank at
least one for one site, two for two through five, and four
for six or more. Thus another grid is conditionally negligible.
The same bounds exclude a grid after planting the six-letter
circuit. Independent exterior degrees at the grid and one
or two uniform partners give the conditional fraction
π_{6+D} by the second moment argument there. This is positive
almost surely.

For a second six-letter circuit the restricted equations
have columns from the identity on odd letters and 2I−11ᵀ
on centers. One or two fresh positions give a unit. Three
to five including an odd give two units. For three centers
alone the determinant −4 and Smith factors 1,2,2 give
O(k³/(Nh²)). Six fresh positions cost O(k⁶/N³).
On the same support only the original target has three
doubles by the formal coefficient test. This proves uniqueness
and hence the six-letter intensity (k)_6/(6N³) ~ η.

After either planting the old tripling colors are distinct
with probability 1−o(1) by the free forms (for grids use
the five free parameters). A mixed seed therefore costs
O(k/l) and a fresh seed O(1/l). Multiple seeds were already
charged in the population calculation. The residual error
o(T) is negligible on every component of nonvanishing
relative mass. All these estimates are before dividing
by the iid distinctness probability. This proves the
probability and conditional laws, including that unrelated
comparisons do not change the asserted scales.

For means, seeds and constant-root witnesses have at most
k partners, and other repeat witnesses at most k². The
five-site term costs O(k/h) after this cap. The remaining
repeat contributions vanish by the witness bounds above,
as do grid comparisons in repeat profiles. All nongrid
all-ABC terms cost o(1) after the N cap. Bounded convergence
of the grid partner fraction times Nγ gives the stated mean.

## Replay and scope

Run `sh replay.sh` here. [check.cpp](check.cpp) uses the
undefined-behavior sanitizer and reproduces [check.txt](check.txt).

* Starting at one double, enumerate connected ternary affine
  bases of four nonconstant rows covering six positions.
  New letters receive consecutive names. This covers a basis
  of every candidate since additions with fresh positions
  are independent. Test all subsets of compatible extensions
  in the hull with cancellation and two appearances per
  position. Full rank modulo 101 certifies rational
  independence. The 555 histories give 50 dependent candidates.
  The checker verifies the six-letter roles on 16 and tests
  every other candidate by permutation against the forced
  collision model. Histories include redundant orderings.
* A separate integer-vector enumeration superposes two
  singleton templates and two leaves sharing a pair. It
  keeps the binary offset separately and directly enumerates
  double and ABC sums on the 20 sites. Exactly the four
  prescribed targets have three doubles, with no ABC there.

The restriction l=o(N) allows every nonzero small multiplier
used in the formal checks to have a diverging image. At
bounded |G[3]| this argument can fail, for example for
|5G| bounded. The proof gives no classification there.
