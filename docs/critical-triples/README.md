# Triple gaps at the fourth-root threshold

Take a uniform k-subset of a finite abelian group G of order N. Group
unordered triples with repetition by sum. Two fibers form a gap if the
numbers of all-distinct, doubled and constant triples agree but the
rational ranks of their multiplicity rows differ. Let X count unordered
gaps. Define

    H = 2G,    h = |H|,    B = |H[2]|,    λ = binom(k,4)/N.

**Theorem.** For k ~ c N^(1/4), c > 0, the law of X is within
O_c(k^(−1/2)) in total variation of the explicit Poisson polynomial
below at the current h,B,λ. The estimate is uniform over groups.
In the limit use λ₀=c⁴/24. As h tends to infinity the law
converges to a point mass at zero. For fixed h,B the limit
depends on no further group data. Distinct feasible pairs with h ≥ 2
give distinct laws. The case h=1 also gives the point mass at zero.

The largest limiting probability of at least one gap, over varying
orders, is

    (1 − exp(−λ₀/4)) (1 − exp(−3λ₀/4)).

It occurs uniquely on C₄ × F₂^r. Here X converges to **8UV**, with
U,V independent Poisson variables of means λ₀/4 and 3λ₀/4. Second
place for every c > 0 goes to C₃ × F₂^r with probability

    1 − (1 − (1 − exp(−λ₀/27))(1 − exp(−20λ₀/27)))³.

There is no change of maximizer at any positive c. A sequence with
liminf strictly above second place must eventually consist of the
winning groups. These are envelopes across orders. At prime orders
tending to infinity the limit is zero. The total variation rate is
sharp in general, even though the winner's hit probability has a
smaller error at the finite parameter λ.

## The random variable and its hit probability

Use h/B separate copies of a binary vector space of size B to index
h colors. Set g=λ/h³. Give each color v an independent good count
U_v of mean g. In each copy introduce the following further independent
Poisson counts Y_a, independent also of all U_v. A signature a is an
unordered multiset of colors, with multiplicity a_v at v. Use one
variable per indicated signature. Zero means may be omitted.

| signature within one copy | mean divided by g |
|---|---:|
| v | 4(h−B)(h−2B) |
| v,v | 6(h−B) |
| v,w distinct | 12(h−B) |
| v,v,w,w with v distinct from w | 6 |
| four distinct colors of binary sum zero | 24 |

The approximating variable is

    Z = 4 Σ_v U_v Σ_a a_v Y_a.

In particular a count shared between colors must be used just once
as a random variable. For an explicit hit probability let T include
each color independently with probability 1−exp(−g). Then

    Pr(Z>0) = 1 − E_T exp(−Σ_{a meeting T} E Y_a).

This finite sum follows by conditioning on the colors with positive
good counts. It can be evaluated in one copy and the no-hit probability
raised to the power h/B.

All subsequential limits follow from the theorem by taking h constant
or diverging, then B constant when h is bounded. For each h the
possible B are one for odd h, or powers of two greater than one
dividing h for even h. Choose an abelian H with the indicated binary
rank, increase the order of each cyclic binary factor by a factor
two to realize it as 2G, and append elementary binary factors.

## Why four letters suffice

First sample y_1,...,y_k independently uniformly from G and color a
letter by v_i=2y_i. Write X' for the true count set to zero if any
letters coincide. Conditioning on distinctness costs at most
binom(k,2)/N in total variation.

A block is a four-set of indices. With S its letter sum, retain every
position i of the block satisfying S=2v_i. Ignore empty signatures.
A block is good at v if all four colors are v and S=2v. Otherwise
its signature is the multiset of retained colors and we call it mixed.

Let J sum 4a_v over **disjoint** pairs consisting of a good block at
v and a mixed block of signature a. The following reduction uses
[#8192](https://github.com/isogeny-labs/crypto/pull/8192), specifically
its marked comparison before division by the label count. Put

    n=k−7,    R_j=n(n+1)...(n+j−1),    L=(k)_8/1152,    t=L/N²,
    R=(284 k^11/N + 9 k^14/N²)/(6L).

For k ≥ 8, in the same iid assignment,

    E|X′−J| ≤ t (R + 8000 k³/N + D_k),

where R is the residual bound just defined and

    D_k = 32/√n + 384/n + 24(24+2k)/R₂ + 96(4k+6)/R₃
          + 32/R₂ + 288/R₃ + 576/R₄.

Here are details of the coupling. Refine the letters by adjoining
their index vectors modulo a binary relation plane, as in #8192.
The 448 plane is spanned by two disjoint four-set indicators and
determines them uniquely. No letter collision is possible in this
refinement. The 448 rule of [#8189](https://github.com/isogeny-labs/crypto/pull/8189)
requires exactly one good block. A position of the other block
contributes four marks if retained and its global color count equals
that of the good color. Matching the good color itself is automatic.
These automatic marks are exactly J, even before requiring distinct
original letters.

The surviving automatic marks inject into true marks since the two
fibers recover their plane. Their expected loss is at most
t · 8000 k³/N by the binary shift argument of #8192. The expected
number of true marks outside all plane refinements is at most tR
by its sparse certificate. All remaining marks are covered by the
other refined counts. Factors t appear because a starred count
multiplied by L/N² is its expectation on iid assignments, with true
counts zeroed on collisions.

For the other 448 marks use the nonautomatic position bound from
[#8191](https://github.com/isogeny-labs/crypto/pull/8191). Before
balance the marked mass is at most 32(h−1)/h³. A different color
needs a prescribed difference between counts of two colors in
e=k−8 exterior draws. Conditional on m hits of either color, the
largest atom is at most 1/√(m+1) by the central binomial bound
(induct on even m and use the adjacent odd ratio). For h ≥ 2,
m is binomial with parameter 2/h. Cauchy–Schwarz and the binomial
identity E[1/(m+1)] ≤ h/(2(e+1)) give the first term of D_k.
For h=1 there is no such match. The remaining binary terms use
the 446, 444, 246 and 244 mass bounds of #8192, dropping 1/h².
The last three terms use the ternary multipliers of #8191. This
proves the reduction without assuming that the full relation kernel
has dimension two.

## Computing the signature intensities

For prescribed ordered colors the chance of a specified sum S,
conditional on those colors, is h/N if the color sum is 2S, zero
otherwise. Indeed each letter is uniform on a coset of G[2]. Thus
each admissible ordered color list with its specified S has probability
1/(Nh³). If v is retained, S=2v and all retained colors lie in
v+H[2]. Translate the colors by −v. Their sum is now zero and the
retained entries are precisely those in H[2]. This identifies the
copies in the table.

* With one retained entry, choose its location in four ways.
  The first outside entry has h−B choices and the second must avoid
  two cosets so that the forced last one is outside too.
* With two retained entries the first outside entry has h−B choices
  and its partner is forced. The retained locations and their order
  give six or twelve choices.
* Three retained entries force a fourth. With four, the binary sum
  condition permits a constant (good), two equal pairs, or four
  distinct colors of sum zero. Their permutation counts are 1,6,24.

Multiplication by the number of blocks gives precisely the displayed
means. Since four offsets sum to zero independently of the choice of
origin, the arbitrary binary coordinates in each copy have no effect.

## Quantitative Poisson approximation

Write M=binom(k,4), d=4 binom(k−1,3). Each block has at most d
other intersecting blocks. A nonempty signature, including a good
one, requires the sum of the other three letters to equal three
times a selected letter. Its probability is at most 4/N. For two
different intersecting blocks, even if the selected letter is the
only private index, the coefficient of that index might be −3.
The following argument handles that case uniformly.

For fixed choices of selected indices the two equations have
coefficients (1,1,1,−3) on their respective supports. If both
blocks have private unit columns, the joint probability is 1/N².
If just one does, combine that column with any unit column of the
other row to get a unit minor. The exceptional case is a common
triple with both private letters selected. Their difference must
be killed by three, giving probability |G[3]|/N² for the two
equations. Since |G[3]| ≤ h, this gives a joint bound 16h/N².

Only 4(k−4) neighbors per block can share a triple. Consequently,
with w(h)=32(h²−1)/h⁵, one explicit bound is

    d_TV(X,Z) ≤ binom(k,2)/N + t (R + 8000 k³/N + D_k)
                + min{ (t + λ²/2) w(h),
                       M [16 + 80d + 192(k−4)h] / N² }.

To see the second alternative, first allow intersecting good and
mixed blocks in J. The chance this changes anything is bounded by
the sum of joint probabilities over neighboring pairs. Replace the
categorical block outcomes by independent copies one at a time.
For any event indicator, subtract its value with the current site
empty when computing the difference of expectations. In each
increment erase all neighboring sites. The erased version has zero
difference because the current site is independent of the whole
nonneighbor collection. Erasure changes an increment by at most
two, and only when both the site and some neighbor are active.
The original-side joint probabilities are bounded as above (or by
products for previously replaced neighbors). The independent-side
products are at most 16/N². Including the possible intersecting
pairs costs at most M[80d + 192(k−4)h]/N².

Finally, at each independent site replace its Bernoulli activity
of probability p by a Poisson count of mean p, marking each arrival
from its conditional category distribution. This costs at most p²
in total variation, by comparing masses at zero and one and the
remaining tail. Poisson splitting and summation give independent
counts as claimed. The unrestricted polynomial in them has law Z.
For the first alternative bound the probability of nonzero outcomes
by the means E J=t w(h) and E Z=λ² w(h)/2. The former follows
from the automatic 448 count of #8191 or from counting disjoint
pairs using the means below.

At k ~ c N^(1/4), the second alternative is O_c(1/k) for h ≤ k,
and the first is O_c(k^(−3)) otherwise. The remaining terms give
the stated uniform rate. Replacing λ by λ₀ costs at most
4|λ−λ₀| by coupling the Poisson counts, since their total intensity
is at most 4λ. No rate of convergence to c itself is required.

## Which groups give different laws?

For each color v write T_v=Σ_a a_v Y_a. From the table,

    Σ_{a containing v} E Y_a = g q,          q=(h−1)(4h−2),
    E T_v = g m,                             m=4(h²−1),
    Var(T_v) = g b,                          b=m+12(h−1).

For distinct v,w the covariance is zero across copies and 12hg
within a copy. Indeed a pair occurs in (B−2)/2 four-distinct
signatures, in addition to the two pair types. Conditioning on
the mixed counts gives

    E Z = 4h g² m = λ² w(h)/2,
    Var(Z)/16 = h g ((g m)² + g b) + h g³ (b + 12h(B−1)).

The mean decreases strictly with h ≥ 2 and the variance at a fixed
such h increases strictly with B. Thus both invariants are visible
in the limiting distribution. The formula for the variance here is
for Z. Total variation convergence alone would not prove convergence
of second moments of X. For the first moment the coupling above does
give convergence, since E X' = Pr(distinct) E X and t ~ λ²/2.

## Comparing all positive window parameters

Let P_h denote the hit probability, with dependence on B understood.
Put a_h=1/h² and b_h=q/h³. The probability of any good block and
the expected number of incident good–mixed pairs give

    P_h ≤ min(1−exp(−a_h λ), (q/h⁵) λ²).

Conversely, on seeing a good color pick the first one by a fixed
order. The probability of a mixed block meeting it is independent
of this selection. Hence

    P_h ≥ (1−exp(−a_h λ))(1−exp(−b_h λ)).

At h=2 the good counts combine and every mixed signature is two
copies of each color. This proves the winner's product law. At h=3
the copies are singletons, so the three independent tests give the
second-place formula.

For i=2,3 compare the lower bound at i with the upper bound at
all h ≥ i+1. Both upper coefficients decrease, so use h=i+1.
For 0<λ≤3/2 the product lower bound divided by λ² decreases.
At λ=3/2 it still exceeds q/h⁵ at the next order. Explicitly,
substituting x−x²/2+x³/6−x⁴/24 for each 1−exp(−x) gives products
greater than 0.207 and 0.101 respectively, versus upper bounds
below 0.186 and 0.093 at that λ.

For λ ≥ 3/2 abbreviate a=a_i, b=b_i and d=a_{i+1}. The complement
of the product is at most

    exp(−aλ) [1 + aλ exp(−(b−a)λ)] < exp(−dλ).

Indeed exp(−(b−a)·3/2) < (a−d)/a, verified already by
exp(x) ≥ 1+x+x²/2 (the right sides are 5/9 and 7/16).
Then use 1+(a−d)λ ≤ exp((a−d)λ). This proves strict separation
on both comparisons. For any fixed λ>0 their margins are positive,
and uniformly so on compact subintervals of (0,∞). The group types
and stability statement follow by the structure theorem and the
uniform approximation.

## A sharp parity correction

For h=2 use independent U,V as above at the finite λ. Write
p_k=binom(k,k/2)2^(−k) for even k and zero for odd k. In the window,

    Law(X) = (1−p_k) Law(8UV) + p_k Law(16UV) + O_c(1/k)

in total variation. In particular the error for the hit probability
is O_c(1/k). Along even k the mass at eight differs from the first
law by p_k Pr(U=V=1) + O_c(1/k) in absolute value, proving sharpness
of the general k^(−1/2) rate at the finite parameter.

To prove this, keep all 448 marks in the coupling, removing 32/√n
from D_k. The two colors are equally likely. Mixed blocks have two
of each, so a disjoint pair contributes eight, doubled exactly when
the two global color counts tie. Write Y for the number of disjoint
good–mixed pairs. Unconditionally its law is within O_c(1/k) of UV
by the same block replacement. Conditional on a tie, first expose
the color sequence. The remaining letters are independent on cosets
of G[2]. A monochrome or two-of-each block has the required sum zero
with probability 2/N. Other blocks are inactive. For intersecting
distinct blocks fix all but one private letter each. Their two sum
constraints now have joint probability at most 4/N². The replacement
thus has the same O_c(1/k) error uniformly in the exposed sequence.
The two Poisson means on a tie are

    (4/N) binom(k/2,4),    (2/N) binom(k/2,2)²,

within O_c(1/k) of λ/4, 3λ/4. Start from the unconditional law of
8Y and add p_k times the difference between the conditional laws of
16Y and 8Y on a tie. This gives the claimed mixture without assuming
independence of the tie and the block counts.

## Sparse matching and checks

As λ decreases to zero at fixed h, the hit probability is
(q/h⁵) λ² + O_h(λ³). The leading event uses one good and one
incident mixed arrival. Together with the mean above this recovers
the two dominant starred constants of #8191 after division by λ²/2.
This sequential limit does not assume that a fixed absolute error
is small relative to every vanishing probability.

Run `sh replay.sh` with C++17 to check both outputs under
undefined-behavior sanitization.

* [blocks.cpp](blocks.cpp) enumerates ordered quadruples in 34 groups
  directly using group addition. It checks the full marked intensity
  table including absent categories and all incidence sums and cross
  terms. [blocks.txt](blocks.txt) includes different binary torsion
  ranks at the same h.
* [samples.cpp](samples.cpp) draws 1500 seeded subsets at each of five
  (k,N) on C₄ times an elementary binary group. One path groups
  every triple and computes ranks modulo two primes. The larger rank
  is exact by Hadamard since their product exceeds 3^32. The second
  counts disjoint blocks and applies the parity correction. In
  [samples.txt](samples.txt), hits count nonzero outcomes, marks are
  total gaps, same_count includes common zeros, same_positive excludes
  them and law_hits is the rounded prediction for the trial count.
  The samples illustrate finite deviations, especially at small k.
  They are not used to certify the asymptotic estimates.
