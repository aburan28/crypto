# Gaussian fluctuations and rare ties in supercritical triple gaps

Let G be finite abelian of order N and take a uniform k-subset.
Group unordered triples with repetition by sum. Count unordered pairs
of fibers with equal numbers of all-distinct, doubled and constant
triples but different rational ranks of the multiplicity rows. Call
this count X. Throughout,

    λ = binom(k,4)/N → ∞,    μ = binom(k−1,3)/N = 4λ/k → 0,
    H = 2G,    h = |H|,    B = |H[2]|.

Thus k grows faster than the fourth root and slower than the cube
root of N. Constants subscripted by h may depend on h alone.

## Results

**Uniform concentration.** Put β=16(h²−1)/h⁵. Over all groups,

    E |X/λ² − β| = O(λ^(−1/2) + μ + k^(−1/2)).

**Central limit theorem.** Fix h ≥ 2 and B. Define p=1/h² and

    C = k² exp(−2μ)/(2h) ·
        [I₀(2μ) − I₀(2pμ) I₀(2(1−p)μ)],
    I₀(2x) = Σ_{j≥0} x^(2j)/(j!)².

With m=4(h²−1), b=m+12(h−1), put

    σ² = 16 [m² + b + 12h(B−1)] / h⁸.

Then (X−C)/λ^(3/2) tends to a centered normal of variance σ².
The same holds with C replaced by E X. In fact

    E X = C + O_h(λ + λ²/√k).

**Two different transitions.** The sparse center βλ² needs a
correction since C=βλ²(1−2μ+O_h(μ²)). At k ~ a N^(3/10) using
the sparse center gives a Gaussian shifted by −β a⁵/(3√24).
Below this scale the shift vanishes. Above it the statistic centered
at βλ² tends to minus infinity on the Gaussian scale.

Let τ be the probability that two specified bins have equal counts
in k uniform draws among h colors. At h=2 it is zero for odd k and
binom(k,k/2)/2^k for even k. At h≥3 it is asymptotic to
√h/(2√(πk)). The **actual variance** satisfies

    Var X = σ² λ³ + binom(h,2) (2β/h)² τ λ⁴
            + o_h(λ³ + τ λ⁴).

For slices with τ=0 the remainder is o_h(λ³). On the maximizing
family C₄ × F₂^r from [#8191](https://github.com/isogeny-labs/crypto/pull/8191),
β=3/2 and σ²=12. For even k the second term becomes comparable
at k of order N^(2/7), strictly before the centering transition.
Above that scale the variance divided by λ³ diverges on even k,
while the Gaussian limit still holds. On odd k this family has no
such term. For h≥3 ties give the same threshold without parity.
Variance convergence of the normalized variables therefore cannot
be inferred from convergence in distribution.

## Four-set input and uniformity

Start with iid letters y_i, of colors v_i=2y_i, and condition on
distinctness at the end. On a four-set of indices with sum S, mark
every position i satisfying S=2v_i. A monochromatic set with all
four positions marked is good. Write U_v for its count at color v.
Let T_v count marked positions of color v on all other four-sets.
Write U,T for the vectors of these counts. Set

    P = 4 Σ_v U_v T_v.

We use the signature table of [#8193](https://github.com/isogeny-labs/crypto/pull/8193).
In particular E U_v=λ/h³, E T_v=mλ/h³. Its reduction to disjoint
pairs is a finite bound, valid also when λ grows. With X' zero on
collisions and J the same product restricted to disjoint four-sets,

    E |X'−J| = O(λ² (k^(−1/2) + μ + μ²)).

Indeed its scale (k)_8/(1152 N²) is O(λ²), the residual in
[#8192](https://github.com/isogeny-labs/crypto/pull/8192) is
O(μ+μ²) and the nonautomatic bound is O(1/√k).

For h ≤ k the sum of the variances of the coordinates of U,T is
O(λ). A single four-set contributes a bounded vector with probability
at most 4/N. Disjoint sets are independent. For a given four-set
there are O(k³) intersecting neighbors, and O(k) sharing a triple.
The joint activity bounds from #8193 are 16/N² and, for those
sharing a triple, 16h/N². They follow by taking one private unit
coefficient per equation, except when both private coefficients
are −3. The latter costs at most |G[3]| ≤ h. Summing bounds for
the inner products gives O(λ(1+μ+hk/N)). The same calculation
bounds E|P−J| by O(λ(μ+hk/N)). Cauchy–Schwarz applied to the
centered vectors gives

    E |P−4 Σ_v E U_v E T_v| = O(λ^(3/2)+λ).

The deterministic product is βλ². When h>k use instead
E J ≤ βλ² by independence on disjoint pairs, and β=O(k^(−3)).
Conditioning the absolute-error estimate on distinctness costs a
factor 1+O(k²/N), proving uniform concentration.

The rest of the proof takes h fixed. It needs finer control than
the first-moment comparison, especially for the variance.

## A count at each root

For each index z count all triples of distinct indices outside z
whose sum is 3y_z. Call their number d_z and let a_z count those
with all three colors v_z. Equivalently, these are the marked
four-sets through z and the good ones through z. Write N_v for
the global color counts. Define

    F_{v,d,a} = #{z : v_z=v, d_z=d, a_z=a},   d≥1,
    F_{v,d} = Σ_a F_{v,d,a}.

Use F also for the vector containing **both** arrays. For each v
write F_v for its slice. Use the signed inner product

    Q(F_v,F_w) = Σ_d F_{v,d} F_{w,d} − Σ_{d,a} F_{v,d,a} F_{w,d,a}.

Define the same-color statistic Y and the extra comparison statistic R by

    Y = (1/2) Σ_v Q(F_v,F_v),
    R = Σ_{v<w} [N_v=N_w] Q(F_v,F_w).

Fix any order of colors. We first prove

    E[(X−Y−R)² | distinct] = o_h(λ³),
    E[|X−Y−R| | distinct] = O_h(λ).

Here X means the actual count evaluated on the distinct assignment.
The estimates below are under iid sampling with the distinctness
indicator when required. Dividing by its probability is harmless.

### Fibers with repeated rows

Project the letters to G/H, an elementary binary group of order N/h.
Suppose first that projected letters are distinct. A target admitting
a repeat 2i+z has a unique odd letter z and equals y_z+s for s in H.
Its repeats are exactly the N_s rows centered at letters of color s.
A constant occurs just when s=v_z. No distinct triple at this target
can use z, since its other two projected letters would coincide.

Call a target dirty if two distinct-letter rows there intersect.
Outside dirty targets the distinct triples have disjoint supports.
Modulo the independent repeats, a distinct triple containing a
noncenter has a private pivot. A triple entirely on centers would
force 3s=v_z+2s by doubling its sum, hence s=v_z. In that case
zzz and the repeats span every center column as a unit vector.
Thus only constant-containing fibers can be dependent, and their
defects (row count minus rank) are precisely a_z. The comparison
between these targets is exactly Y+R, apart from dirty targets.

For a dirty target count a witness consisting of z and two triples
sharing one letter. They share at most one by cancellation. In the
binary projection this gives two four-set equations on six labels
with two common labels. Denote the total number of such projected
witnesses by D. Then

    E D = O_h(k⁶/N²),    E D² = O_h(μ²).

For the second bound expose a first witness. In the second, new
labels of column rank two cost O_h(k⁶/N²) in total, those of rank
one cost O_h(k²/N) since each nonzero column type occurs twice,
and no new labels cost O(1). Here ranks are of the two projected
equations restricted to fresh columns. Each dirty target affects
O_h(k) comparisons among targets with repeats. The errors are
therefore O_h(kμ²) in first moment and O_h(k²μ²) in second moment.

### Projected collisions

There are at most hk targets with repeats, so the squared error
from two or more projected collision pairs is O_h(k⁴ · k⁴/N²)
in expectation. Any two different collision equations have rank
two. This is O_h(λ²). For first moments even one collision costs
O_h(k² · k²/N)=O_h(λ).

For the second moment one collision pair i,j needs special care.
Condition on this specified projected coincidence, costing h/N,
and retain only outcomes with no other coincidence and distinct
actual letters. Write s=y_i+y_j in H. For every other odd letter z
there is a distinct triple ijz at y_z+s. These abundant rows might
appear to supply order k possible partners per dependent fiber.
But **every** ordinary target of this color already has this row.

More precisely let D₄ count four-sets with zero projected sum.
For roots outside the pair, a distinct row using its root must be
ijz. Any other distinct row at a target with repeats of that root
gives a projected four-set. There are at most 2h targets with odd
letter in the pair. All ordinary targets with just the row ijz in
addition to repeats are independent, by cancellation after removing
z from every row (any dependence has coefficient sum zero).
They have repeated count N_s. If the color counts are all distinct
and within k/(4h) of k/h, they have no gap partners. Another
ordinary partner with one distinct row and the same repeated count
would have to use color s, hence also ijz at its own root.
A target with both odd letters has repeated count at least
2·3k/(4h), more than any single count.

Consequently the error in counts with repeats is O_h((1+D₄)²)
on these typical colors, and O_h(k(1+D₄)) otherwise. For Y+R
use that roots with d_z positive require a projected four-set.
Under the specified coincidence the exceptional color probability
is o_h(1), since the remaining k−2 colors are still iid. Each
projected four-set on the retained outcomes uses at most one of
i,j, so D₄ is bounded by twice the count after deleting j.
Its fourth moment on those outcomes is O_h(λ⁴). Indeed in a list
of four sets each disjoint addition costs O_h(λ), an intersecting
addition with fresh labels O_h(μ), and one using only earlier
labels O(1). By Cauchy–Schwarz the collision contribution summed
over pairs is at most

    O_h(k²/N) · (O_h(λ⁴) + o_h(k²λ²)) = o_h(λ³).

### Fibers without repeats

Here a gap requires a dependent list of all-distinct triples. Take
a minimally dependent sublist with rational coefficients. Its
intersection graph is connected by minimality. All coefficients
are nonzero, every letter is used twice or more, and there are at
least six rows. Indeed each row needs at least three opposite-sign
rows to cover its letters by cancellation.

Let r be the binary row rank. A connected basis can be built one
row at a time. A dependent row lies on the support already reached,
so if any letters remain outside, connectivity supplies a touching
row introducing one. Finish with independent rows on that support.
The first j basis rows thus use at most 2j+1 labels. Their
differences have rank j−1 because each row has odd mass. For
j=7 this already bounds the probability of any such witness by
O_h(k^15/N⁶)=O_h(μ⁶/k³).

If r≤6, at most 2^(r−1) odd vectors in the span force r≥4.
No basis row has two private columns in the basis, since these
would always occur together throughout the span, violating either
cancellation or repeated use. Thus the support size is at most 2r
by counting incidences. Equality requires one private letter per
row and all other letters of degree two. These degree-two letters
form a connected simple cycle on the basis rows. A sum of a proper
subset of at least two basis rows then has weight at least four
(count private letters and the cycle cut). The full sum has weight
r. So no extra triple is possible and equality is excluded.

At r=4 this leaves at most seven letters. Six pair-compatible
triples need at least seven, since on six each letter has degree
at most two. On seven the three unused pairs of six triples have
even degrees and form a triangle. Adding it gives seven triples
with every pair covered once. Each row meets every other, so the
Gram matrix is twice the identity plus the all-ones matrix and is
nonsingular. This excludes dependence for either six or seven rows.

For r=5,6 the resulting probability bounds are O_h(k⁹/N⁴) and
O_h(k^11/N⁵). Together all cases cost O_h(μ⁴/k³). There are at
most O(k³) potential partners per dependent target. To control
the **number** of dependent targets, count the bounded basis
witnesses above with multiplicity. Each determines its target.
Their count has second moment O_h(μ⁴/k³) as well. The extension
argument is given next.

Require the connected basis (or seven-row prefix) to have no
letter common to all rows. This is always possible. If all circuit
rows shared a letter they would have disjoint private pairs. Start
with two meeting at x, choosing one of them adjacent to a row missing
x, and take that row third. Such a choice follows by taking a path
from an intersecting pair to the first row missing their intersection.
Any three different odd vectors are binary independent.

Expose one witness. A disjoint second one costs its original bound.
For an intersecting second one let t be the rank of its differences
on fresh columns only. There are at most 3t fresh labels. For t=0
use the absence of a common letter. For t=1 there are two distinct
fresh row patterns. A repeated pattern has weight at most one by
cancellation. If the other is a singleton of weight three, it must
overlap the repeated pattern by connectivity. For t≥2 traverse the
rows in connected order starting at an old letter. Each row adding
fresh labels adds at most two and increases the row rank on fresh
columns. Thus at most 2(t+1) ≤ 3t labels are added. The conditional
cost summed over extensions is O_h(k^(3t)/N^t)=O_h(1) by binary
projection. All pattern counts here are bounded absolutely since
each witness has at most seven rows.

Multiplying the second moment by O(k⁶) gives O_h(k³μ⁴)=o_h(λ³).
The first moment costs O_h(μ⁴). This finishes the two claimed
comparisons between actual and rooted counts.

## Histogram centering and fluctuations

The following estimates are for iid letters. Write P_d,a for the
joint probability of d arrivals with a good ones under independent
Poisson counts of means pμ and (1−p)μ for good and other arrivals.
Use the deterministic vector f given by f_{v,d,a}=k P_d,a/h with
the analogous sum coordinates. Then

    ||E F−f||₁ = O_h(μ²).

Indeed, conditional on a root letter, each outside triple has
arrival probability 1/N, of which fraction 1/h² is good (two
colors can be chosen freely and the third is forced). Disjoint
triples are independent. Intersecting distinct triples have joint
probability 1/N² by private columns. The categorical replacement
proof of #8193, with O(k³) sites and O(k²) neighbors, costs
O(k⁵/N²) in total variation per root. Sum over roots and include
both arrays. Summing the Poisson kernel gives

    (1/2) Σ_v Q(f_v,f_v) = C.

The two squared norms here correspond to equal total counts and
equal counts in each of the two independent categories respectively.
The zero-count terms cancel.

Let F⁰ be the linear version of F that replaces a root of degree
d by d degree-one roots, with a good arrivals and d−a other arrivals. Its
coordinates are determined by 4U and T. We claim

    E ||(F−F⁰)−E(F−F⁰)||₂² = O_h(kμ²).

Use the independent-coordinate Efron–Stein inequality on the vector
(sum the scalar inequalities). Resampling one letter affects only
arrivals on four-sets containing it. At a root the difference
function has bounded increments on inserting or removing one
arrival and vanishes at degrees zero and one. Delete the affected
arrivals and then insert the replacements. Its total change in norm
is bounded by a constant times the number of pairs of distinct
arrivals at the same root with at least one using the resampled
index, before and after resampling.

For a fixed index the expected pair count is O_h(k⁶/N²)=O_h(μ²).
The union uses at most seven labels including that index and the
two projected four-set indicators are independent over F₂. To sum
a second pair, columns of the two equations have types 10,01,11
of sizes at most three each. Rank one on fresh labels costs
O_h(k³/N), rank two O_h(k⁶/N²), and no fresh labels O(1).
This gives the same second-moment order, proving the claim.

### The linear Gaussian limit

The vector (U,T), after centering and division by √λ, converges
with all moments to the Gaussian obtained by giving each signature
in #8193 an independent centered normal with variance its Poisson
mean divided by λ, and applying the same linear aggregation.

To verify this, expand any fixed joint cumulant in four-set
indicators. A disconnected intersection graph gives zero by
independence. Order connected lists so each later set touches an
earlier one. In every product of moments in the cumulant formula,
the first set costs O_h(λ) summed over labels. A later set adding
s>0 fresh labels costs O_h(k^s/N) by its projected four-set
equation, since these labels are fresh even within the relevant
moment factor. Here s≤3. With no fresh labels there are O(1)
choices. All cumulants are therefore O_h(λ), and lists with two
different sets cost O_h(λμ). For covariance the identical-set
term has the categorical diagonal intensities with product-of-means
subtraction O_h(λ/N). Higher normalized cumulants vanish. The
moment-cumulant identity and Gaussian moment determinacy prove the
claim, including the bounded moments used below.

Put Δ=F−f. We have E||Δ||₂²=O_h(λ) and

    E||Δ||₂⁴ = o_h(λ³).

For the latter, the centered nonlinear remainder above has second
moment O_h(λμ). Its norm is bounded by a constant times the
total arrival count plus its mean. This total is linear in U,T.
Below a sufficiently large constant times λ, multiply the second
moment by O_h(λ²). Above that threshold the fourth-moment tail is
o_h(λ³) by the centered moment bounds just proved (for example use
the eighth moment). The linear part has fourth moment O_h(λ²).

Consequently the quadratic remainder in Y is negligible in L²
on scale λ^(3/2). In the linear term replace Δ by F⁰−E F⁰ and f
by its first-order degree-one terms. The errors in the two factors
have L² norm o_h(√λ) and deterministic norm O_h(λμ) respectively.
The resulting expansion is

    Y−C = (4λ/h³) [m Σ_v (U_v−E U_v) + Σ_v (T_v−E T_v)]
          + o_{L²,h}(λ^(3/2)).

Also E Y−C=O_h(λ) by the mean and second-moment estimates for Δ.
The two sums in brackets have limiting covariance zero on scale
√λ. Their limiting variances after division by √λ are h/h³
and h[b+12h(B−1)]/h³ by the incidence sums in #8193. This proves
the stated σ² for Y. Conditioning on distinctness preserves the
expansion and moment limit by uniform integrability of the normalized
linear square. It changes the mean by at most O_h(λ^(3/2) k/√N)
by Cauchy–Schwarz, which is O_h(λ) since √λ k/√N=O(μ).

## Ties and the true variance

For clarity all color conditioning in this section initially uses
iid letters. For h≥3, Fourier inversion for the count difference
has characteristic function 1−2(1−cos t)/h. Its modulus is strictly
below one off zero on [−π,π], and its expansion at zero gives the
stated τ by Gaussian integration. For h=2 use the binomial formula.
Two different tie conditions have joint probability O_h(1/k).
Indeed the two difference vectors of the multinomial counts are
linearly independent on the fixed-total hyperplane. In the two
dimensional Fourier integral the modulus equals one only at
finitely many points, since the increment differences span rank
two. The positive definite covariance gives Gaussian decay near
each such point and exponential decay elsewhere.

Conditional on a prescribed color sequence, letters are independent
uniform on the specified cosets of G[2]. Each marked four-set
condition with consistent colors fixes the letter sum and costs
h/N. The connected-list moment bounds above apply uniformly to
these conditional variables, using a fresh letter as a pivot for
the sum. Thus the normalized total arrival count divided by λ
has bounded moments of every fixed order uniformly in the sequence.
The expected total of arrivals at roots of degree ≥2 is O_h(kμ²)
by the intersecting-pair estimate with the same fresh pivots.

Whenever all color frequencies tend to 1/h, the conditional means
of U_v/λ and T_v/λ tend to 1/h³ and m/h³. Indeed the distribution
of four colors drawn without replacement from that sequence tends
to the uniform product, and the conditional weights are h/N for
compatible lists. The conditional variance bounds and the estimate
for roots of degree ≥2 now give, for distinct v,w,

    Q(F_v,F_w)/λ² → 2β/h

in probability and in second moment about this constant. The two
degree-one terms are good at v times other at w and vice versa.
These conclusions hold given one tie of positive probability,
since exponential concentration of color frequencies survives
division by τ. Conditioning also on distinct letters changes
probabilities by O_h(k²/N) uniformly in the colors, by the
coset union bound. In particular each tie probability becomes
τ(1+O_h(k²/N)).

Thus under the distinct-letter law,

    E R = O_h(τ λ²),
    E R² = binom(h,2) τ λ⁴ [(2β/h)² + o_h(1)].

The simultaneous ties contribute O_h(λ⁴/k) when h≥3 by the
conditional moment bounds. If τ=0 both expressions vanish.
The cross term with Y−C is o_h(λ³+τ λ⁴) by Cauchy–Schwarz because
the normalized square for Y−C is uniformly integrable and R
is supported on an event of vanishing probability. Applying the
L² comparison with X and subtracting the squared mean shift
proves the variance formula. The first-moment comparison gives
the claimed mean estimate. Finally R vanishes in probability
without rescaling, and √λ/√k → 0, so centering at either C or
the true mean gives the same Gaussian limit.

## Reproduction and limits

Run `sh replay.sh` here using g++ with C++17 special functions.
It builds both checks with undefined-behavior sanitization and
compares the saved outputs.

* [moments.cpp](moments.cpp) enumerates ordered color quadruples
  and compatible sums in 16 groups. It computes the integer squared
  gradient sum directly, which equals h⁹σ², without using the
  signature table. For six values of μ per group it also evaluates
  the centering kernel by enumerating binomial marks at each Poisson
  degree through 32 and compares with the Bessel formula at absolute
  plus relative tolerance 10^(−12). This part is numerical.
* [check.cpp](check.cpp) compares the rooted rule to direct triple
  grouping on C₄ times elementary binary factors. Rational rank is
  the larger of the two ranks modulo 1000000007 and 1000000009,
  since their product exceeds the Hadamard bound 3^32. The five
  fixtures in [check.txt](check.txt) exercise an ordinary pair,
  a tie, two arrivals at a root, a projected collision without a
  tie and a collision with a tie. The last deliberately falls
  outside the regular rule. In each seeded sample the checker
  requires agreement when projections are distinct, tested targets
  with repeats have disjoint distinct triples, and tested targets
  without repeats are independent. Targets with fewer than four
  rows cannot participate in a gap. The last three columns count
  regular samples with gaps, with comparisons changed by ties,
  and with a root having multiple arrivals, respectively.

These tests check finite identities and examples. They do not fit
the asymptotic constants from samples. The fixed-h Gaussian theorem
does not address unbounded h or a positive limiting μ. In particular
its degree-one linearization uses μ → 0.
