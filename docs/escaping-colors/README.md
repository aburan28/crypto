# When the number of colors grows at cube-root density

Let G be finite abelian of order N. Take a uniform k-subset and group
unordered triples with repetition by sum. Let X count unordered pairs
of fibers with equal numbers of all-distinct, doubled and constant
triples but different rational ranks of the multiplicity rows. Assume

    k ~ c N^(1/3),    μ = binom(k−1,3)/N → u = c³/6 > 0,
    H = 2G,    h = |H| → ∞,    λ = binom(k,4)/(Nh²) = kμ/(4h²).

Write π_j for the Poisson(u) mass, φ for the standard normal density,
and R = Σ_{j≥0} π_j π_{j+1}. All results are for actual subset
sampling, with no assumption on the invariant factors beyond those
stated.

## Probability, size and two transitions

**The hit threshold is h of order √k.** For h=o(k),

    Pr(X>0) ~ 1−exp(−λ).

For all h growing faster than √k the probability tends to zero,
including when |3G| stays bounded. In particular for h ~ a√k with
0<a<∞ the limiting probability is 1−exp(−u/(4a²)).

**The critical count has a compound Poisson limit.** In that window,

    X / √(kh)  →  Σ_{i=1}^P φ(Z_i) Σ_{j=1}^4 π_{1+D_ij},
    E X / √(kh)  →  (u/a²) R / (2√π).

The first arrow is convergence in distribution. Here P is Poisson
of mean u/(4a²), the Z_i are standard normal, the D_ij are Poisson
of mean u and these inputs are mutually independent. The four terms
in a block share **one** normal variable. The count depends both
on additional arrivals in an occupied fiber and on how many colors
have exactly the same population as the block color.

**The size transition starts earlier.** Put

    n=k/h,   M=h/√n,   S=n(1+M),   F=4λ R [n + √(kh)/(2√π)].

For h=o(√k), X/F tends to one in L¹. More generally E X ~ F
throughout h=o(k^(3/5)), including both sides of the hit threshold.
The same-color and tied-color terms are comparable at h of order
k^(1/3). Below that scale this matches the large-h expansion of
[#8196](https://github.com/isogeny-labs/crypto/pull/8196).
Above the hit threshold but still with h=o(k), conditional on a hit,
X/√(kh) converges to the single-block law (P=1 in the display).
We do not infer convergence of conditional means beyond the stated
first-moment range.

## Witnesses and exceptional probabilities

Use iid letters y_i, conditioned on distinctness for actual counts.
The collision probability is O(k²/N)=O(1/k). Set v_i=2y_i, called
the color. A good block is a four-set of indices with common color
v and sum 2v. Its probability is 1/(Nh²). Indeed after specifying
the color the fourth letter is forced by the first three and has
that color. Let W count these blocks in the iid assignment, so E W=λ.

We recall the star test of #8196. A dependent fiber admits a
rational dependence active on an all-distinct triple ABC. Choose
three other active rows touching A,B,C respectively. By cancellation
no pair of rows shares two occurrences. Subtract ABC and let g₂,g₃
be the gcds of the 2- and 3-minors of these three differences.
The exhaustive table there bounds the expected number of relevant
stars by O(1/k) except for three types.
Smaller (1,2) stars use at most five letters and have mass
O(k⁵/(N²h)), which is covered by the O(1/k) term.

* (2,4) forces AAz, BBz, CCz. The equalities give 2z=2A=2B=2C,
  so these four letters form a good block with constant zzz.
* (1,2) on six letters costs O(1/h). A refinement below is needed
  for the mean.
* (3,0) gives ABC with its three constants. For l=|3G| its
  expectation is O(1/l) since fixing A requires 3B=3A and forces C.

A hit involving the last type also needs another constant-containing
target with the same count of constants. Given the three letters,
the other k−3 triples of the form iii have iid sums uniform on 3G.
When l≥2 a specified difference of two counts has largest atom
O(min(1,√(l/k))) by conditioning on their combined occupancy and
using the central binomial bound. There are at most l−1 partners.
At l=1 two constant-containing targets are impossible. Consequently

    Pr(X>0) ≤ λ + O(1/k + 1/h + min(1/l,√(l/k))).

The minimum is O(k^(−1/3)). For h=o(k), l≥N/h by disjointness
of G[2] and G[3], so the error here is o(λ). In fact when h=o(k)
the hit probability outside the event of a good block is o(λ)
and o(1), using just the three exceptional estimates. When applying
these statements to subsets, divide iid witness bounds by the
distinctness probability.

### Eliminating the six-letter loss in the mean

Assume h=o(k). We show that the expected count of dependent
targets not witnessed by good blocks is O(1/k+1/h²) on distinct
assignments. Only (1,2) on six letters remains to check. Condition
on its sum equations under iid sampling, before enforcing inequalities.
The affine binary coset of its four row residues is a plane.
A further all-old row outside that coset hits with probability
O(h/N). Indeed translate the six letters by an independent uniform
linear map from the binary index space modulo the two differences
to G[2]. This preserves the equations and randomizes an outside
difference over G[2]. If the additional row is a new doubled
center with old odd letter outside the coset, only membership of
the required double in H is needed. The same argument modulo H
costs at most h²/N since the image of G[2] has size at least N/h².
There are boundedly many old choices. A touching row with a fresh
unit entry costs O(k²/N) in total by a fresh pivot.

[patterns.cpp](patterns.cpp) independently classifies these stars
on exactly six letters. Up to relabeling the possibilities are as
follows.

1. Four all-distinct rows exhaust the coset. Their rational
   independence forces another active touching row, so the preceding
   bounds suffice.
2. ABC, Axx, Byy, Czz have binary coset ABC,A,B,C (letters here
   denote singleton vectors). The active center x must be covered
   by another row. It cannot be doubled there by cancellation.
   No unused all-old residue in the coset covers x, and x as an
   odd letter is outside the coset.
3. ABC, AAz, BBz, Cxy have only the displayed two all-distinct
   residues and the singleton z as usable residues. Cover x again.
   The only additional possibility inside the coset is xxz.
   This requires 2x=2A, of probability 1/h since the sum equations
   allow x free and force y from it.

Thus conditional extension costs O(1/k+1/h) since h²/N=O(1/k).
Multiplying by the initial O(1/h) bound proves the assertion.
For targets without any repeat the total expected **gap count**
is O(1) by the affine circuit proof of #8196. Every target with
a repeat has at most kh possible partners, since the sum lies in
a translate of H by an odd letter. Hence gaps with no good witness
on the dependent side contribute O(1+h+k/h) in expectation.

## Planting a good block

The following arguments use h=o(k) and h→∞. Plant a fixed finite
number of disjoint good blocks by conditioning on their events.
Their colors are independent uniform on H. Within each block choose
three letters independently in the specified color coset and force
the fourth. Equivalently the offsets in G[2] sum to zero, so any
three are independent. All exterior letters are still iid.

For any root z let d_z count triples of distinct other indices
summing to 3y_z. Write N_v for color populations. For a block I of
color v define its score

    Z_I = Σ_{z in I} #{w : N_{v_w}=N_v and d_w=d_z}.

It includes the roots themselves. Let Y be the sum of these scores
over all good blocks. We first analyze Y and later bound its error
as a proxy for X.

### Tied populations under planting

For each planted color v write m_v=N_v and let L_v be the number
of **other** colors with this population. For a fixed number of
planted blocks their colors are distinct with probability 1−o(1).
The standardized counts (m_v−n)/√n converge jointly to independent
standard normals by the multinomial central limit theorem. The
finite planted offsets are negligible. Along subsequences M→b
with 0≤b≤∞, jointly for the planted colors,

    m_v(1+L_v)/S  →  W_b,

with independent limits across blocks. For finite b,
W_b=(1+Pois(bφ(Z)))/(1+b), with the Poisson draw conditional
on Z. For infinite b, W_∞=φ(Z).

Here is a justification including moment control. Given the
populations of the finitely many planted colors, the remaining
balls are uniform on the remaining colors. On compact standardized
ranges, the chance that j distinct new colors have prescribed
populations matching designated planted ones is

    n^(−j/2) (∏ φ((m_v−n)/√n) + o(1)),

one factor per new color. Apply Stirling's binomial local formula
successively. After each specified bin, the next mean changes from
n by O_j(√n/h + 1/h) and its variance is asymptotic to n.
Planted counts coincide with probability O(1/√n) by the two-bin
atom bound. Thus the mixed factorial moments for finite b are
those of conditionally independent Poisson variables. For infinite
b the first two moments give concentration after division by M.

All fixed moments of m_v(1+L_v)/S stay bounded, even allowing
coincident planted colors. For m_v≤2n, condition just on that
population. Each of finitely many further specified unplanted
bins has conditional point mass O_j(1/√n) by the same sequential
binomial bound. Planted bins themselves add a bounded count.
For m_v>2n, the same bound holds up to m_v≤k/(2(j+1)) when
bounding a j-th factorial moment, since at least a fixed fraction
of the balls remain. Use bounded moments of m_v/n. Beyond that
cutoff a binomial upper tail is exponentially small in k, enough
even for the deterministic bound k/S≤k. This proves uniform
integrability and permits removing the compact range restriction.
In particular E W_b=(1+b/(2√π))/(1+b) with the continuous
interpretation at infinity.

### Additional arrivals and the partner histogram

For a fixed list of planted roots and at most two more specified
ordinary roots, the joint law of the color sequence and the
additional degrees is within O(1/k) in total variation of the same
color sequence with independent Poisson(μ) degrees. Subtract one
forced arrival per planted root and none at ordinary roots.
The bound is averaged over colors and is uniform in the indices.

To verify this, expose all planted letters and specified roots.
Two different targets coincide with probability O(h/N). Within
one block this follows from independence of two offsets and the
fact that multiplication by three acts as identity on G[2].
Delete unforced triples touching the exposed set. Those with a
fresh entry cost O(k²/N). For all-old triples an equation with a
nonzero offset coefficient after eliminating each planted sum
costs at most h/N. The only vanishing binary supports of size four
are entire planted blocks, already counted. This uses the fact
that the root is excluded from its own triples.

For triples on the remaining indices, condition also on all colors.
Each site has hit probability h/N for a compatible target (its
three colors must sum to three times the root color), zero otherwise.
Arrivals are categorical since the targets are distinct. The
intersecting-site Poisson replacement of #8196 works for any fixed
number of targets. Averaging over colors, a pair of different
intersecting sites costs O(1/N²) for both joint hits and products
of conditional probabilities, by the two private entries. A squared
single-site probability costs O(h/N²). Thus the error is
O((k⁵+hk³)/N²). Each conditional intensity has variance O(hk³/N²)
by pairwise independence of the color sums, and mean μ+O(1/k).
The first absolute deviations are O(1/k) since h≤k. Coupling
Poisson variables by adding the difference of their means proves
the assertion. No independence conditional on an atypical histogram
is assumed.

For any fixed degree d, among the m_v(1+L_v) eligible roots the
number of degree d differs from π_d m_v(1+L_v) by o(S) in L².
Indeed exclude the bounded planted set and center each indicator
at the Poisson(μ) mass. In the squared sum, different indices cost
O(1/k) apiece by the joint approximation, which permits arbitrary
color tests. Diagonals cost O(k) in total. Divide by S²≥kh.
Now replace μ by u. Truncation at large d is justified by tightness
of the planted degrees and the population moment bounds.

Consequently Z_I/S converges jointly under disjoint planting to
independent marks

    W_b Σ_{j=1}^4 π_{1+D_j},

where the D_j are independent Poisson(u) and independent of W_b.
All fixed moments converge by the same population bound, since
Z_I≤4m_v(1+L_v).

## From planted samples back to subsets

For a fixed number of ordered different blocks, disjoint planting
contributes (1+O(1/k))λ^j to the j-th factorial moment of W.
To bound overlaps traverse a connected component in touching order.
After the first block any touching block adding s=1,2,3 indices
has to match the common color and solve one sum, costing at most

    O(k^s /(N h^(s−1)))

summed over choices. This tends to zero. An addition without fresh
indices costs O(1), and the second distinct block of a component
must add at least one index. Each component starts at cost O(λ).
In particular E W²=O(λ+λ²) and ordered overlapping pairs have
expectation O(λ(1/k²+1/(kh)+1/h²)). Thinning by bounded tests
of the scores retains these upper bounds.

At h ~ a√k, the factorial moments on disjoint sets of mark values
whose boundaries have limiting probability zero therefore give a
Poisson number of independent marks with the law above. This
follows by the multivariate factorial moment criterion for the
counts in any finite partition. Truncating large marks costs
arbitrarily little by the one-block moment bound. Since M→∞
and S ~ √(kh), this proves the claimed distribution for Y.
For λ→∞, disjoint two-block planting and the same bounds show
concentration of Y/(λ S) about its planted mean on that scale.
Explicitly, first truncate each normalized score at a fixed level,
use the second moment with diagonal O(λ) and overlapping pairs
o(λ), then remove the truncation in L¹ by the one-block bound.
Every subsequence has a further one on which M converges in
[0,∞]. The planted mean formula thus gives E Y ~ F for h=o(k)
and Y/F → 1 in L¹ when λ→∞.

### Comparing the actual ranks

For iid sampling let X' be zero on duplicate letters. The following
bound holds even when λ tends to zero.

    E |X'−Y| = O(1+h+k/h+λ+λ²).

Here and below the gap count in this comparison is evaluated on
actual distinct letters. We give details because a rare failure
of a planted test could otherwise invalidate the first moment.

Call a root irregular if its constant target has another odd
letter in a repeat, has a distinct row through the root or has
two intersecting distinct arrivals. For a regular root the repeats
span all center columns of its own color, since zzz is present.
All other rows are disjoint away from the root. The defect is
exactly the number of arriving triples with every color equal to
the root color, equivalently the number of good blocks through
the root. Indeed every other arrival has a private noncenter
column. The profile at a regular root is determined by its color
population and degree.

Under a single planting the probability of a letter collision is
O(k²/N+h/N). Each planted root is irregular with probability
O(1/k) on distinct assignments. Here are bounds for the possible
failures.

* Another repeat with a fresh odd letter costs O(k²/N), except
  fresh constants, which cost O(kh/N). For a different planted
  odd letter, a necessary condition is that its projection in
  G/H coincide with the root's. Two planted offsets are independent
  in G[2], whose image has size at least N/h². This costs O(h²/N).
* A distinct triple through the root costs O(k²/N) with a fresh
  letter. With both other letters planted their sum would force
  them equal, since both have the same double as the root.
* Apart from the forced arrival, triples touching any other
  planted index cost O(k²/N). Among wholly exterior triples a
  meeting pair costs O(k⁵/N²).

For an ordinary root the same O(1/k) bound holds. For repeats
with planted odd letter and fresh center use the necessary equality
of projections at cost h/N per planted odd letter. All-planted
repeats hit a fresh root's triple with probability at most h/N.
The other repeat estimates are unchanged. A row through the root
with two planted letters requires their sum to equal its double.
For distinct planted letters this requires them to have equal
projection, costing O(h²/N). Other rows and intersections are
bounded as before, with an all-planted arrival costing O(h/N).
All estimates here use h≤k.

Thus the expected number of irregular roots conditional on one
planting is bounded. Each irregular planted root loses at most k
comparisons for its constant target, and each irregular partner
loses at most one per planted root. Charging collisions the full
4k also costs O(1) per planting. Gaps with a lower fiber lacking
the good witness cost O(1+h+k/h) by the star argument. On the
remaining regular comparisons Y counts precisely the desired pairs
whenever one root has one good block and the other has none.
Pairs with both roots supported on blocks cost O(W²) in total,
including self comparisons. An overcount from a root supported
on multiple blocks versus unsupported partners costs at most a
constant times k times the number of overlapping block pairs.
By the overlap bound this is O(λ+λ²) in expectation. Summing
gives the asserted comparison.

For h=o(k^(3/5)) the error is o(F). For example the term h
compared to k^(3/2)/h^(3/2) requires h^(5/2)=o(k^(3/2)),
and λ² compared to k²/h³ saves a factor 1/h. Dividing out the
distinctness probability proves the mean and L¹ assertions and
transfers the critical law. All marks are strictly positive almost
surely. The lower bound on the critical hit probability follows
by convergence in distribution and the upper bound by the
good-block count and the exceptional probability.

When λ→0 with h=o(k), the chance of two blocks is o(λ).
Conditional on planting one, another block has probability o(1)
by the same bounds. On distinct letters the four planted roots
are regular with probability tending to one, and only O(1)
irregular partners in expectation need be discarded. Thus the
single-block score gives a hit with probability tending to one.
The probability of any gap without a good witness on the dependent
side is o(λ) by the star bounds. These arguments also give the
conditional single-block distribution by summing over the
possible planted supports and dividing by the hit probability.

## Bounded tripling image

For completeness suppose l=|3G| is fixed. Then h≥N/l and the
hit probability away from the constant-containing profiles is
O(1/k) by the star test (a good star forces a constant).
When l=1 there are no two constant targets. For fixed l≥2 let
τ_l(k) be the probability of equal populations for two specified
bins among l equiprobable bins. Put p=1/l² and

    C_l(u) = (1/(2l)) Σ_d π_d²
             [1 − Σ_{j=0}^d (binom(d,j) p^j (1−p)^(d−j))²].

Then

    Pr(X>0) = binom(l,2) τ_l(k) · 2l C_l(u) + o(1/√k).

This includes the parity obstruction when l=2 and k is odd
(the hit probability there is O(1/k)). For even k at l=2 use
τ₂(k)=binom(k,k/2)/2^k. For l≥3, τ_l(k) ~ √l/(2√(πk))
by the difference walk as in [#8195](https://github.com/isogeny-labs/crypto/pull/8195).

Indeed color the letters now by their **triples** in 3G. With
probability 1−O(1/k) no nonconstant repeat hits one of the l
targets and no two distinct triples in a given target intersect,
by a unit pivot and the two-private-pivot bound. Thus the defects
are counts of arriving triples entirely on the constant columns
of their own target. Two different targets require tied populations.
On any given possible tie of order k^(−1/2), all frequencies still
tend to 1/l by exponential concentration. Given these colors, a
distinct triple is compatible with target t if the three colors
sum to 3t. Its hit probability then is l/N by uniformity on
cosets of G[3]. The conditional Poisson replacement costs O_l(1/k)
for the fixed set of targets. Each has limiting arrival mean u,
of which fraction p is entirely on its constant columns. The two
independent lists match in length but differ in defect with
probability tending to 2l C_l(u). Two different ties cost O_l(1/k)
by the two-dimensional local bound in #8195. Summation proves the
formula, with collision conditioning costing only O(1/k).

## Native verification and limits

Run `sh replay.sh` using g++ with C++17 special functions. The
replay uses undefined-behavior sanitization.

* [patterns.cpp](patterns.cpp) generates the six-letter cases of
  the (1,2) exception, computes the minors and checks each binary
  coset. [patterns.txt](patterns.txt) gives the shape counts.
* [occupancy.cpp](occupancy.cpp) computes the expected partner pool
  under a single planting directly by binomial conditioning and
  compares the adjacent Poisson sum to exp(−2u) I₁(2u).
  [occupancy.txt](occupancy.txt) gives ratios to the separate
  leading terms n and √(kh)/(2√π) at k=h² and k=h³.
* [samples.cpp](samples.cpp) counts gaps from every triple in
  seeded subsets of C_m × F₂^r, independently counting good
  blocks by four-sets. The larger rank modulo two primes gives
  rational rank exactly by Hadamard, since 3^32 is less than
  their product. [samples.txt](samples.txt) reports hits,
  intersections, total counts and rounded Poisson hit predictions.
  Small samples show both missed and extra hits. They are
  illustrations of finite deviations.

Constants in the O bounds may depend on a compact positive range
for k³/N. The window parameter a is taken fixed and positive.
The results do not classify all rare conditional laws for h
comparable to k or larger.
