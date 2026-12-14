# Profile-conditioned onset in the fourth-root window

Let N tend through primes. Read a uniform permutation of Z/N up to
k letters. At sum t take every unordered triple with repetition,
recording the counts (D,R,C) of distinct-letter triples, doubles and
constants. Call this the profile. The multiplicity rows have rational
rank r and defect Δ=D+R+C−r. Let Y count unordered pairs of different
sums with matching profiles and X the pairs among them with unequal
rank. A dependence persists when adding letters.

We use [SG #8208](https://github.com/isogeny-labs/crypto/pull/8208)
for local laws, [DD #8209](https://github.com/isogeny-labs/crypto/pull/8209)
for the excess threshold and [EW #8210](https://github.com/isogeny-labs/crypto/pull/8210)
for the circuit window and equal-positive-defect estimate. Write

    c = c_e = 2.346830130… ,      b = N^(1/4),
    m = median first dependence at one fixed sum (lower median),
    k(x) = floor(m + xb),         μ = binom(m,3)/N,
    Q = Σ_{j≥0} (exp(−c²)c^(2j)/j!)²,
    p = Q/(2√(πμ)),              A = binom(N,2) p.

EW gives m ~ c√N and allows its macroscopic-circuit median instead
with shift o(b). Y(k(x))/A → 1 in L². For a pair e write I_e(j)
for a profile tie at size j and T_e for the first size at which
either sum has a dependence. Use one permutation for all sizes.

## Results

**Freeze the tie at the median.** For any fixed pair e,

    E X(k(x))/A = Pr(T_e ≤ k(x) | I_e(m)) + o(1).            (1)

The error tends to zero uniformly on compact x intervals. In fact
at each such x, with the same coupling,

    X(k(x))/A − A^(−1) Σ_e 1{I_e(m), T_e ≤ k(x)} → 0 in L². (2)

This is an approximation by an increasing random function. An
individual pair need not keep its tie.

**Shape.** Every sequence of primes admits a subsequence with a
locally uniform limit of the normalized expectations. Every such
limit is a distribution function with strictly positive real
analytic density and limits 0 and 1 at the two ends. For every
fixed a>1 it is a probability law convolved with a centered normal
of variance

    σ₁² = c(1−q₁)(1−1/a)/q₁,    q₁ = 1−exp(−a² c²).

Consequently every fixed interior height has a unique crossing in
each limiting curve. The half-height lies within O(b) of m in
sample size for the conditional cdf in (1). The result does not
identify a common limiting curve or put m within O(b) of round(c√N).

**Fluctuations.** Along further subsequences the normalized counts
at any finite list of x converge jointly in law to evaluations of
a random cdf F. Its mean is the curve above. Section 4 gives a
Gaussian representation for all its mixed moments and an exact
four-target criterion for concentration. In particular the possible
limiting variance is real analytic in x. Either it vanishes everywhere
or it is positive except at isolated points on that subsequence.

## 1. Local smoothing that preserves dependence

Fix d disjoint pairs of targets and a bounded interval of x including
zero. For pair i let G_i be the signed D difference, and let M_i
indicate equality of both remaining counts. For an event H depending
on the occurrence of dependence at these targets at finitely many
sizes in the interval, uniformly over choices of evaluation sizes
j_i in the interval we have, for fixed 0<η<1,

    p^(−d) Pr(H, all I_i(j_i))
      = E[1_H W_η(m)] + O_d(η) + o(1),                       (3)

    W_η(j) = ∏_i [M_i(j) 1{|G_i(j)|≤l}/((2l+1)p)],
    l = floor(η b).

The o(1) here is for fixed η. The hypotheses on H include arbitrary
Boolean combinations of the indicated events. We give details
because a weak central limit theorem alone cannot condition on ties.

Take h=floor(εm) early positions in the smallest prefix under
consideration and pair them with h unused positions beyond the
largest prefix. Reveal unordered options and everything else,
leaving independent fair orientations. Split the h positions among
the d pairs. For each i seek one option giving exactly one D row
at the first target of i and nothing else at any of the 2d targets,
with the other option giving nothing anywhere. Test against the
common early base with the h positions removed. Exclude options
creating repeats. Discard positions touched by any potential row
through two different option positions or through an option and
a later position up to the largest prefix.

With superpolynomial reliability there are Ω_d(m) usable bits per
pair for sufficiently small fixed ε. Here and below this means
failure smaller than every inverse power of m. Indeed for candidate
label y the 2d base pair sums required are target minus y. The
joint Poisson pair law SG §1 gives positive limiting fractions for
the specified one-hit pattern and for all misses, bounded below as
ε decreases. Changing one base letter affects O_d(m) candidates,
so transposition concentration gives exponential tails at scale N.
Base letters and repeat exceptions cost O_d(m) candidates. Sampling
the paired options off this base gives Ω_d(h) positions per group
by the same concentration with bounded change per transposition.
The interfering rows have expected count O_d(h²m/N + hbm/N)
by translation symmetry of each triple of positions. Count them
using all alternatives. DD §1 gives superpolynomial concentration
at scale m for these index restrictions. Each row spoils at most
three positions, proving the assertion by choosing ε small.

After exposing the remaining bits, every selected row has a private
column. No dependence event or repeat count at the tested sizes
uses the selected bits. Each G_i(j_i) is an offset plus an independent
fair binomial of length Ω_d(m). The maximum mass is O(1/b), and
successive masses differ by O(1/b²). For example Fourier inversion
bounds the latter by the integral of O(|u|)|cos(u/2)|^length on
[−π,π]. Replacing each zero atom by the average on [−l,l] thus
costs O_d(η b^(−d)) in the joint probability by telescoping.
Failures remain negligible after division by p^d.

It remains to move the bands to m. Over O(b) steps each signed
difference changes by o_P(b). To verify this, first sample the
ordered letters iid. The O(b m²) triples of distinct indices added
over the steps have centered signed indicators of variance ≤2/N
and are pairwise uncorrelated by independence of two distinct
sum forms. The variance is O(b). Conditioning on distinct letters
costs a bounded factor in this second moment. New doubles and
constants have probability O(bm/N)=o(1). For fixed η the band
boundaries have vanishing ambiguity by the continuous Gaussian
limit of G_i(m)/b from SG §1. Since the weights are bounded for
fixed η this proves (3). The same reasoning works for any bounded
number of deterministic sizes differing from m by O(b), with
bounds uniform over distinct target labels.

## 2. From the local estimate to a random cdf

Write V(j) for the number of ties at j with T_e≤j. EW §3 gives
E|V−X|=O(N²/m)=o(A) in the window. All fixed moments of Y(j)/A
are bounded. Indeed a product of h tie indicators with v distinct
targets and u connected components costs O_h(b^(−v+u)) by the
SG §1 forest bound, taking a spanning forest. After summing labels
and normalizing the contribution is

    O_h(N^(v−2h) b^(h−v+u)).

It vanishes unless the edges are disjoint, since u≤v/2 and b=N^(1/4).
Thus the fourth moment bound upgrades the V replacement to L².
The same estimate applies to ties at m.

Compare V(k(x)) with the sum in (2). For a single pair use (3)
with H={T_e≤k(x)} to move the tie to m, sending η to zero after N.
The SG tie probability is asymptotic to p and affine symmetry
makes the ordered pair law independent of the pair. This proves (1).
For the squared difference use (3) on two disjoint pairs with H
the intersection of their hit events. The four terms from expanding
the product have the same main term, so cancel up to o(p²).
For overlapping pairs even the crude O(N³) total is o(A²).
This proves (2), also for deterministic x varying in a compact set.

Let ν_N be the empirical law of (T_e−m)/b among ties at m, using
unit mass at zero if there are none. Since Y(m)/A→1 in L², the
cdf of ν_N can replace the sum divided by A in (2). These random
probability measures are tight in distribution. Indeed the mean
laws are tight by (1), EW's two outer limits and a diagonal argument.
If no fixed large window sufficed, one could choose successively
larger fixed endpoints and primes with the same tail discrepancy,
keeping endpoint times b equal to o(m), contradicting EW. Tightness
of the mean implies tightness of the random measures by Markov
on a sequence of compact intervals with summable tail bounds and
Prokhorov's theorem. Extract a weak limit in distribution ν.

## 3. A joint smoothing formula

Choose d disjoint pairs uniformly, independently of the permutation.
Condition on all d ties at m. We calculate the joint law of
((T_i−m)/b)_i. Its marginals are tight. To see this and identify
its subsequential limit, for any bounded continuous test on d
coordinates sum it over d-tuples of ties and divide by A^d.
Overlapping tuples cost o(1) in mean by §2. Replacing A by Y(m)
in the empirical average costs o(1) in mean by moment bounds
and convergence of Y(m)/A. For the constant test this also gives
joint tie probability asymptotic to p^d. Hence the conditional
laws converge along the extracted subsequence to E[ν^⊗d], the
mixture obtained by drawing d times independently from ν given ν.

Fix a>1, take L=floor(a m), and expose the first L letters as
a set. Mark a letter incident if it lies on any row at any of
the 2d targets within this set. Let U be their number. Then

    q_L=U/L → q_d=1−exp(−d a² c²) in probability.

For a uniform root letter the remaining distinct pairs must miss
2d different shifts for isolation, giving the limit by SG §1.
Repeats at the root have probability O_d(L/N). Concentration
follows as in EW §2 by the good-list argument for changed rows.

Order the incident and isolated letters separately and interleave
uniformly. Conditional on the set and the incident order, write
J_i for the first incident prefix with a dependence in pair i
(use U+1 if absent). The number K_j of incident letters up to
position j has hypergeometric law Hyp(L,U,j). The hit at size j
is precisely K_j≥J_i. Define

    B_i=(J_i−m q_L)/(b q_L),   σ_d²=c(1−q_d)(1−1/a)/q_d

with arbitrary B_i when q_L=0. Conditional on the incident data,
the joint hit probability at k(x_i) differs in mean absolute error
by o(1) from

    Φ(min_i (x_i−B_i)/σ_d).                                 (4)

Indeed (K_m−m q_L)/(b q_L) has asymptotically normal cdf with
variance σ_d² uniformly in the threshold by EW §2. Each increment
K_{k(x_i)}−K_m is q_L x_i b+o_P(b) by hypergeometric variance
O(b) for that segment. A vanishing normalized error in the maximum
threshold is harmless by the uniform cdf estimate, or first
sandwich within fixed tolerance and then let it decrease.
The common interleaving supplies one Gaussian shared by all pairs.

The tie weight still depends on the interleaving. Replace W_η(m)
in (3) by the same band weight computed on the first floor(m q_L)
incident letters alone. Call this weight W*. For fixed η the
replacement costs o(1) in L¹. Here is a justification that allows
the incident prefix to have a random position in the permutation.
Its position is m+O_P(b) by bracketing with K at m±Mb, using
q_L bounded away from zero with high probability and then taking
M large. Throughout this deterministic bracket each signed G_i
differs from its value at m by o_P(b), uniformly. To verify uniformity
use a grid of mesh at most δb, including m. At grid points use §1.
Within a grid interval each unsigned D increases by at most
O(δb)+o_P(b), by the same iid triple calculation for its centered
increment with mean O(δb+1), followed by conditioning. There are
only finitely many intervals for fixed M,δ. Send δ to zero. Repeats
do not change throughout the bracket with high probability. Now use
the continuous band boundaries as in §1. Isolated letters contribute
nothing to these profiles, proving the replacement.

The weight W* is bounded for fixed η and measurable before
interleaving. Its expectation is 1+O_d(η)+o(1) by (3) with no hit
condition. Combining (3) and (4), the conditional joint onset cdf
at fixed x_i is therefore within O_d(η)+o(1) of the cdf of

    B + σ_d Z (1,…,1)                                      (5)

under the normalized W* tilt of the incident data, with Z an
independent standard normal. In particular this calculation does
not assume that conditioning on an exact lattice tie preserves a
hypergeometric law.

Take η down to zero sufficiently slowly along the subsequence,
by diagonalizing over a countable dense grid of continuity points
of the limiting marginals, also testing each marginal alone.
Then (5) converges to E[ν^⊗d]. The tilted B laws are tight because
the sums and the Gaussian noise are tight. Extracting a further
limit gives a probability measure ρ_d with

    E[ν^⊗d] = Law(B + σ_d Z (1,…,1)),    B ~ ρ_d independent of Z.   (6)

For fixed a and a specified left side this residual law is unique
by division of characteristic functions by the nonvanishing
Gaussian factor. This does not assert that different prime
subsequences have the same residual law.

## 4. Limits, concentration and centering

For d=1, (6) gives the stated shape. Gaussian convolution has
positive density everywhere and extends analytically, since the
complex Gaussian kernel on any compact set of arguments is bounded
uniformly over real shifts. Thus Eν has no atoms and ν almost surely
has no atom at any **specified** x. This suffices for joint evaluation
at finite deterministic lists via weak convergence, proving the
random cdf assertion with F(x)=ν((−∞,x]). The mean cdfs converge
locally uniformly by continuity and monotonicity, and (1) transfers
that conclusion to the normalized expectations. Tightness and
strict increase also give convergence of every interior conditional
quantile on a subsequence with a limiting mean curve.

For any d and fixed x_i the mixed moment E ∏_i F(x_i) equals the
integral of (4) against ρ_d by (6). In particular

    lim Var(X(k(x))/A)
      = ∫ Φ((x−max(B₁,B₂))/σ₂) dρ₂(B) − (E F(x))².          (7)

The limit is along the chosen subsequence, by (2). Both terms
are real analytic by Gaussian smoothing. This proves the variance
alternative. The four-target test is consequently exact. At x,
concentration in mean square about the expectation holds iff
the joint conditional probability of two hits at k(x), given
both ties at m on uniform disjoint pairs, differs from the square
of the one-pair conditional probability by o(1). This equivalence
also follows on the full sequence by subsequence extraction.
Vanishing at every rational x on a limit forces a deterministic
cdf by right continuity. Neither the single Gaussian shared in
(6) nor separate Gaussian marginals imply independence of hits.

For a unique limiting mean curve it suffices and is necessary
that the one-pair residual limit be unique across subsequences
at a fixed a. The missing statistic is the distribution of the
incident-order threshold under the shrinking profile bands.
For an absolute center one also needs the displacement
(m−round(c√N))/b, for which EW §4 gives an unconditioned
incident-prefix criterion. Centering at m removes this unknown
translation. The proof gives neither a value for the translation
nor factorization of the four-target law. It gives finite-dimensional
convergence only, with no claim of uniform sample-path convergence.

## 5. Native finite check

Run `sh replay.sh` with C++17, GMP C++ headers and UBSan.
[check.cpp](check.cpp) reuses integer elimination from EW and
enumerates both complete fiber systems at sums 0 and 1 for all
131072 subsets at N=17. The median of first dependence is 9.
Subset and superset zeta transforms count nested pairs with a
tie at the median. Direct enumeration of both sides from each
tied median set verifies the whole conditional cdf, including
normalization and monotonicity. The first columns in
[check.txt](check.txt) instead use ties at the current k.
At k=9 there are 1122 ties and 951 with some dependence. Of those,
613 have equal positive defect, leaving 338 gaps. The large
finite discrepancy illustrates why the EW loss estimate and
the asymptotic freezing argument are separate steps. This check
tests the finite identities only.
