# The global cube-root envelope for triple gaps

Let G be any finite abelian group of order N. Choose a uniform k-subset
and group its unordered triples with repetition by sum. Let X count
unordered pairs of fibers with the same counts of all-distinct, doubled
and constant triples but different rational ranks of the multiplicity
rows. Set

    H = 2G,   h = |H|,   μ = binom(k−1,3)/N.

We take k ~ c N^(1/3) with c>0. All error bounds are uniform over
groups and over k³/N in any fixed compact subinterval of (0,∞).

## Theorem

Let π_d(t) be a Poisson mass of mean t and p=h^(−2). Define

    C_h(t) = (1/(2h)) Σ_{d≥0} π_d(t)²
             · [1 − Σ_{i=0}^d (binom(d,i) p^i (1−p)^(d−i))²].

For h≥2 let τ_h(k) be the probability of equal occupancies in two
specified bins after k independent uniform draws among h bins. Put
τ₁=0. Then

    E X = k² C_h(μ) [1 + (h−1) τ_h(k)] + O(k),
    E |X/k² − C_h(μ)| = O(k^(−1/2)).

In particular E X/k² = O(h^(−3) + 1/k). This removes the fixed-h
hypothesis of [#8195](https://github.com/isogeny-labs/crypto/pull/8195)
for leading-order control and the mean correction. It does not
extend that paper's fluctuation theorem to growing h.

**Sharp comparison.** Write t=c³/6. The maximum limiting normalized
expectation over varying orders is C₂(t), uniquely attained by
C₄ × F₂^r. Second place is C₃(t), uniquely attained by C₃ × F₂^r.
Their ratio C₃(t)/C₂(t) is strictly below 2/3 at every t>0, with
supremum 2/3. No other family overtakes the winner. In particular
liminf above C₃(t) forces the maximizing group eventually. The same
classification holds for limits in probability.

These envelopes need not be available at each order. At prime orders
the limit is zero. More generally, write N=m·2^r with m odd. If
m≥3 is fixed and r grows, every exact maximizer for all
sufficiently large r is the product of an abelian group of order
m with F₂^r. For m=1 the exact winner is C₄ × F₂^(r−2). Indeed
h ranges over m times the possible binary indices. The strict
limiting margins below exclude all larger indices uniformly, and
h=1 gives zero leading term. For odd parts m with several group
structures, the formula only identifies the winning **index**.
It need not distinguish the exact finite counts within that index.

## Ordering the constants

The inner sum in the formula for C_h is a collision probability.
Fourier inversion writes it as the average over −π ≤ θ ≤ π of

    (1 − 4p(1−p) sin²(θ/2))^d.

For d>0 the complementary probability strictly decreases with h
on integers h≥2. Thus h C_h(t) strictly decreases there. Also
C₁=0, and the structure theorem identifies precisely the two group
types with h=2,3. The stability claims follow from the uniform errors.

For fixed h≥2, the bracket tends to one as d grows by dominated
convergence. The weights π_d(t)² have sum asymptotic to
1/√(4πt) by Fourier inversion of exp(−2t(1−cos θ)) and Gaussian
scaling. Any fixed initial segment contributes exponentially little.
Hence C_h(t) ~ 1/(2h√(4πt)) as t grows, proving sharpness of 2/3.
For t in compact positive intervals, C_h(t) is comparable to h^(−3)
for h≥2. Use the term d=1 below and the union bound 2dp for the
bracket above. Moreover τ_h(k)=O(min(1,√(h/k))) by conditioning
on the number M of hits of the two bins. The conditional probability
is at most 1/√(M+1) by the central binomial bound, and
E[1/(M+1)] ≤ h/(2(k+1)). Thus for h=o(k^(1/3)), h≥2, the leading
estimate of the mean is relative as well as absolute. In general the correction is bounded
by O(h^(−3/2) k^(−1/2)) on the normalized scale, hence by
O(h^(−3) + 1/k) by the arithmetic-geometric mean inequality.

## Counting targets without assumptions on torsion

We start with independent uniform letters y_1,...,y_k. Conditioning
on distinctness costs a factor 1+O(k²/N)=1+O(1/k) in nonnegative
upper bounds. In counting witnesses we impose pair cancellation,
valid on distinct letters. Two triples in one fiber can share at
most one occurrence. Call 2i+z a repeat with center i and odd
letter z, including constants i=z. In a single fiber the centers
are distinct and their rows are independent by strict diagonal
dominance on the center columns. A dependent fiber therefore has
a rational dependence active on some all-distinct row ABC.

Orient a gap with the lower rank first. We prove the following
bounds for expected numbers of gaps.

| profile | upper bound |
|---|---:|
| no repeats | O(1) |
| repeats but no constant | O(k) |
| at least one constant | O(k + k²/h²) |

### All-distinct circuits over arbitrary groups

Take a minimal rational dependence in an all-distinct fiber.
Its triples are connected by intersections, each letter occurs at
least twice and there are at least six triples. Indeed each row
needs at least three opposite-sign rows to cover its letters.
The support size s is at least eight. On at most six letters a
linear triple system has at most four rows by the degree bound.
On seven letters six rows leave three unused pairs of even degrees,
forming a triangle. Adding this triangle gives the seven-row
system with Gram matrix twice the identity plus the all-ones matrix,
hence independence even for its sublists.

For any prime take an affine basis of the rows modulo that prime.
If its size is b, its differences have rank b−1. The basis covers
the support. No basis row can have two private letters since they
would occur together in every row using either of them. Thus s≤2b
by counting incidences. Equality requires one private letter per
row and degree two elsewhere. The shared letters then give a
simple 2-regular graph on the basis rows. In an affine combination
using j nonzero coefficients the private letters alone give j
nonzero entries. For j=2 there are at least two more entries from
the cut. For j=3 with a nonempty cut there is at least one more.
A triangular component is ruled out by the choice of basis.
We choose the basis to
be connected. Start with one row, add a touching row with
a fresh letter until all letters are covered, then finish the affine
basis. Fresh coordinates ensure affine independence. Consequently
the graph in the equality case is a single cycle of length b≥4.
There is no extra triple. A rational dependence on equal-mass rows
gives an affine dependence modulo every prime by taking primitive
integer coefficients, so equality is impossible.

For 8≤s≤13 we have difference rank at least floor(s/2) at every
prime. The corresponding first Smith factors are one. Thus the
expected number of these bounded witnesses is at most a constant
times

    k^s / N^floor(s/2) = O(k^(−3)).

For larger support take a connected prefix introducing fresh letters
until first reaching 14 or 15. The first row costs O(k³) and
each addition costs O(k²/N) by a fresh unit pivot. At least six
additions are needed. Again the bound is O(k^(−3)). Each witness
fixes its target and there are O(k³) possible partners. This proves
the first line without requiring a large binary quotient.

### A four-row test for the other profiles

For the active ABC choose an active neighbor touching each of A,B,C.
They are different by cancellation. As in
[#8192](https://github.com/isogeny-labs/crypto/pull/8192), call this
a star. Let s count its letters, and g₂,g₃ be the gcds of the
2- and 3-minors of the three differences from ABC. Here we use
only the star in the lower fiber. The following exhaustive local
bounds are certified by [stars.cpp](stars.cpp).

| (g₂,g₃) | support or shape | expected witnesses |
|---|---|---:|
| (1,1) | s≤8 | O(1/k) |
| (1,1) | s=9, with a touching extension | O(1/k) |
| (1,2) | s≤6 | O(1/h) |
| (1,3), (1,4), (1,5), (1,6) | s≤5 | O(1/k) |
| (2,4) | AAz, BBz, CCz | O(k/h²) |
| (3,0) | AAA, BBB, CCC | O(1) |

Indeed a fixed pattern costs O(k^s) labelings. At rank three the
first Smith factor is one (a difference has a unit entry). The
other two are g₂ and g₃/g₂. A factor d imposes probability
|G[d]|/N in the independent Smith coordinates. Use |G[2]|/N=1/h,
dropping the final restriction when g₂=1 and s≤5 if necessary.
For the last line the sum equality ABC=AAA already costs 1/N.
In the penultimate line doubling z=B+C−A gives 2z=2A, since
2A=2B=2C. Thus the fiber necessarily contains zzz.

At s=9 the three neighbors each have a private pair. The star is
independent over the rationals, so another active row touches its
support, or restriction there would contradict independence.
There are O(k²) possible touching rows. Solve for one letter of
each private pair from its sum equation. The remaining six letters
are free. For every compatible touching row, including repeats,
its sum minus ABC in the free and fresh variables has coefficient
gcd one. The checker verifies this after substitution, so the added
cost is O(k²/N).

The checker fixes ABC on positions 0,1,2. For each neighbor it
inserts the prescribed touched letter and fills the remaining
sorted pair from all nine labels, retaining exactly the lists
respecting cancellation. The six outside labels are not reduced
by symmetry. It checks 20230 lists and 15300 extensions using up
to two further fresh letters. See [stars.txt](stars.txt).

A constant in the profile limits the number of possible partners
to k. This proves the third line of the profile bounds. If there
are repeats but no constants, the last two star types are impossible.
Here the key saving is that **all repeat targets lie in the union
of k translates of H**, so there are at most min(kh,k²) possible
partners per witness. The factor h cancels the cost 1/h of the
(1,2) stars, and the other types cost at most O(k) comparisons
as well. This proves the table. In particular for h≥√k the
entire expected count is O(k), already enough for both conclusions.

## Comparing pairs of constant targets for h≤√k

Write v_z=2y_z for the color of letter z and N_v for its multiplicity.
At root z take all triples of distinct other indices summing to
3y_z. Label a triple good if all three colors equal v_z, mixed
otherwise. Denote the total number by d_z and the good count by a_z.
Let Y count unordered pairs z,w with

    N_{v_z}=N_{v_w},    d_z=d_w,    a_z≠a_w.

Under iid sampling let X' be X set to zero on collisions. Then
E|X'−Y|=O(k). To see this, collisions cost O(k) in the comparison
of Y with the constant-profile part since both counts are at most
k². For a fixed root the following exceptions together cost O(1/k).

* Another odd letter occurs in a repeat at 3y_z. A different
  constant hits with probability |G[3]|/N≤h/N since G[3] lies in
  2G. All other repeats with odd letter different from z cost
  O(k²/N) in total by a unit pivot.
* An all-distinct row through z is present, costing O(k²/N).
* Two distinct arriving triples meet, costing O(k⁵/N²) by private
  unit pivots.

Discarding such roots and their targets costs O(k) comparisons in
expectation. At every remaining target the repeats span the center
columns since zzz is present. Each mixed arrival has a private
noncenter column and each good arrival is in the repeat span.
Thus the defect equals a_z and the profile is determined by
d_z,N_{v_z}. The earlier table controls nonconstant profiles.

### A uniform two-root approximation

Fix two indices z,w and set m=k−2, t=binom(m,3)/N.
Remove triples involving either root from the two arrival lists,
costing O(k²/N) in probability. If 3y_z=3y_w ignore the pair at
cost ≤h/N. For both lists only the m exterior indices remain.

Condition on all colors and both root letters. At either target
of color v (meaning the root has color v), a triple is compatible
if its colors sum to 3v. A compatible triple hits with probability
h/N by uniformity on cosets of G[2]. The good ones have three
colors v. For each root let

    L_v = (h/N) · number of compatible exterior triples,
    U_v = (h/N) binom(S_v,3),

where S_v counts exterior letters of color v. Replace the two
lists' four counts by independent Poisson variables with good
and mixed means U_v,L_v−U_v for each list.

The expected total variation cost is O(1/k), **averaged over the
exterior colors**. Indeed each triple is a categorical site with
at most one hit since the targets are different. For sites sharing
a letter use the sum of joint probabilities and products of
marginals, plus the sum of squared site probabilities for Poisson
replacement. This bound up to an absolute factor follows by
telescoping independent copies, erasing intersecting sites in each
increment as in [#8193](https://github.com/isogeny-labs/crypto/pull/8193).
For two different sites, their color sums are independent uniform
on H by private entries. Thus each prescribed pair of compatibilities
has probability 1/h². Conditional joint hits cost (h/N)² by the
same private entries. Products of conditional marginals have the
same bound on average. A squared site probability costs O(h/N²)
on average. The total is O((k⁵+hk³)/N²)=O(1/k). This argument
also controls costs multiplied by any color event. It does not
require a uniform conditional bound for atypical color sequences.

Let F denote the probability of equal total counts but different
good counts for the two independent Poisson lists. As a function
of the four nonnegative means it has bounded first and second
derivatives by the Poisson forward difference identities for a
bounded indicator. At deterministic means (pt,(1−p)t) for each
list its value is 2h C_h(t), by binomial thinning. We next justify
using these means to accuracy O(1/k) in the pair probability.

The exterior colors are still iid for fixed root letters. By
pairwise independence of different triple sums,

    E L_v=t,    Var L_v ≤ h binom(m,3)/N² = O(h/k³).

Hence L_v may be replaced to first order in absolute error, even
on a tie. More precisely work in the original nonnegative means,
using the Lipschitz bound on the joint changes of L_v and U_v.
For the good mean,

    E U_v=pt,    Var U_v=O(1/(k h³)).

Indeed pairs sharing one, two or three positions contribute at
most a constant times (h/N)² times
k⁵/h⁵ + k⁴/h⁴ + k³/h³, respectively. These estimates give
O(1/k) error by second-order Taylor expansion when root colors
agree. The linear terms have zero expectation and no tie test
is needed.

For different colors v,w we require S_v=S_w. At h≥3 condition
on S_v=j. A tie requires j≤m/2, and S_w then has binomial law
with m−j trials and probability 1/(h−1). Its largest atom is
O(√(h/k)) by the binomial bound from Stirling's formula. Hence

    E[1_{S_v=S_w} |U_v−pt|] ≤ O(√(h/k)) √Var U_v = O(1/k).

The same holds for w. At h=2 the tie fixes j=m/2 if possible,
giving |U_v−pt|=O(1/k) directly. Therefore the deterministic
Poisson value works in both cases.

Averaging over root colors, the probability of a counted pair is

    [1/h + (1−1/h) τ_h(m)] · 2h C_h(t) + O(1/k).

To change τ_h(m) to τ_h(k), write the occupancy difference as
a symmetric walk. Its characteristic function is
φ(θ)=1−2(1−cos θ)/h. The difference of the two integrals is
bounded in absolute value by the supremum of
|φ|^m (1−φ²), which is O(1/k), including at h=2.
Also |μ−t|=O(1/k), so the bounded Poisson derivative estimate
permits the change of t to μ. Multiplying by binom(k,2) and
conditioning on distinctness proves the expected-count formula,
since E X'=O(k²).

### Absolute concentration

In Y omit all pairs of unequal colors to get Y₀. The same pair
estimate gives E(Y−Y₀)=O(k^(3/2)) by the bounds on τ and C_h.
For Y₀ resample one letter i. Besides its own root, only roots
of arriving triples containing i can change. The number of such
incidences has bounded second moment uniformly for h≤√k. Indeed
an incidence is a marked four-set through i with one letter the
root, the other three summing to three times that root. There
are O(k³) choices of mass 1/N each. Two different supports cost
1/N² by private unit pivots unless both private positions are
roots and the same three nonroots are shared. When only one
private unit pivot is available, pair it with any unit column
of the opposite equation. In the exception the cost is
|G[3]|/N² ≤ h/N², and there are only O(k⁴) such pairs through i.
On identical supports use the one-event bound.

Each affected root changes at most k comparisons. The variance
of Y₀ is therefore O(k³) by Efron–Stein. Cauchy–Schwarz, the
O(k) first-moment comparison to X' and conditioning on distinctness
give the uniform absolute concentration claim.

## Native checks and scope

Run `sh replay.sh` using g++ with C++17 special functions. The
replay enables undefined-behavior sanitization and checks both
saved outputs.

* [stars.cpp](stars.cpp) performs the exhaustive integer calculation
  used in the proof, independently of the pattern generator of #8192.
* [compare.cpp](compare.cpp) compares the positive binomial series
  to the Bessel expression of #8195 for 2≤h≤64 and four parameter
  values, and tests strict ordering of h C_h. It then directly
  groups every triple in seeded samples from C_m × F₂^r. Rational
  ranks are the larger of two modular ranks, exact by Hadamard
  since the product of the primes exceeds 3^32. It checks the
  defect formula on regular roots and the accounting bound when
  roots are discarded. The finite root model in this check retains
  distinct triples through their own root, flagged as exceptions.
  In [compare.txt](compare.txt), pure and other are actual gap
  totals with and without constants. The two model columns split
  comparisons by equal color versus different colors tied in size.
  The error column sums absolute deviations from the pure total.
  Predicted is the rounded asymptotic mean with tie correction
  times the trial count. The seeded counts illustrate substantial
  finite-order deviations at k=24. They do not certify the limit.

The uniform errors control absolute counts on the k² scale. They
do not determine the leading nonzero term when h is so large that
the predicted count is of order k or less.
