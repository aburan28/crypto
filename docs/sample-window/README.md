# Sample paths of critical triple-profile rank gaps

Use a uniform permutation of Z/N for N prime. At prefix size k,
the unordered triples allowing repetition at sum t have profile
(D,R,C) counting distinct-letter triples, doubles and constants.
The rational multiplicity matrix has defect Δ equal to rows minus
rank. Let I_e(k) indicate equal profiles at a pair e of different
sums, and T_e be the first prefix with positive defect at either.
Y counts tied pairs and X counts ties with unequal ranks.

We use [SG #8208](https://github.com/isogeny-labs/crypto/pull/8208),
[DD #8209](https://github.com/isogeny-labs/crypto/pull/8209),
[EW #8210](https://github.com/isogeny-labs/crypto/pull/8210)
and [PW #8211](https://github.com/isogeny-labs/crypto/pull/8211).
As in PW, m is the lower median of first dependence at a single
sum, c=2.346830130… the excess threshold, m ~ c√N, and

    b=N^(1/4),   k(x)=floor(m+xb),    μ=binom(m,3)/N,
    Q=Σ_{j≥0} (exp(−c²)c^(2j)/j!)²,   p=Q/(2√(πμ)),
    A=binom(N,2)p ≍ N²/b.

Let ν_N put equal mass on (T_e−m)/b for pairs tied at m (unit
mass at zero if none). PW gives tightness of these random measures
and convergence of the counts at finitely many x along any
subsequence with ν_N converging in distribution to ν.

**Theorem.** Every such ν almost surely has a density f with

    E ∫_R f(x)^r dx < ∞      for every finite r≥1.

In particular its cdf F is almost surely globally Hölder of every
order strictly between 0 and 1. Moreover for every fixed K,

    sup_{|x|≤K} | X(k(x))/A − ν_N((−∞,x]) | → 0 in probability.   (1)

Thus linearly interpolated counts converge in distribution in the
topology of uniform convergence on compact intervals along the same
subsequences, to F. This also applies to the step paths with the
uniform distance on each compact interval. We give a single scalar
test for concentration and show why Gaussian smoothing and these
regularity conclusions alone cannot prove it. Uniqueness of the
subsequential law and determinism remain separate open questions.

## 1. Joint private coordinates

All estimates below concern boundedly many uniformly random distinct
targets, independent of the permutation. Prefix sizes are in a fixed
window m+O(b). Constants may depend on the number of targets.
Superpolynomial error means smaller than every inverse power of b.

**Degree choices.** PW §1 gives independent fair bits for any fixed
number d of disjoint pairs. Pair εm early positions (rounded) with
unused alternatives beyond the window. A usable bit adds a single
D row at the first target of its pair with a private column, or adds
nothing, throughout the window. It affects no other tested target,
repeat, defect or circuit. Except with superpolynomial error there
are Ω(m) such bits per pair. The construction uses only the two
options, the common base and the other potential rows before exposing
orientations. It works with arbitrarily small fixed ε. Conditional
on all other choices the signed degree differences are independent
shifted binomials at any specified sizes with maximum atom O(1/b)
and successive atom differences O(1/b²). In particular tie constraints
cost O(b^(−d)) even in conjunction with events invariant under the
degree bits, multiplying the probability of those events, plus
superpolynomial error.

**Avoidance.** At one size write S for the sample. For each target
having a circuit on at least α√N letters choose the first such
circuit in lexicographic order of rows by letter, with α as in EW.
A circuit is a minimal dependent row set. Call its support W.
The probability that a given target has a smaller circuit is O(1/m)
by EW §1. For a fixed list of l targets we need Ω(m) members of W
isolated at all other targets, meaning incident to no row there.

Here is a bound conditional on S, uniform in the initial witness.
For all but superpolynomially rare samples the fraction of ordered
lists for which any chosen W has fewer than κ_l m such members is

    O_l(log b / b)                                              (2)

for some κ_l>0. The bound remains valid with twice κ_l by choosing
it small enough. To prove it let Z(s) indicate absence of distinct
pairs in S summing to s, with spatial average z. With the specified
reliability z is bounded below by a positive constant and

    max_{u≠0} | N^(−1) Σ_s Z(s)Z(s+u) − z² | = O(log b / b).

Indeed the centered expression has expectation O(1/N) by dilation
symmetry and zero sum over shifts. One letter affects O(m) pair
sums, so transposition concentration and a union bound give the
display, using the pair law for z. For any subset of ≥κm letters,
the fraction x in it satisfying Z(w−x)=1 has mean z over w and
variance O_κ(log b/b) by the display. Repeated rows at w affect
O(1) letters in expectation. Chebyshev and Markov leave a fixed
positive fraction except for O_κ(log b/b) of w. Expose the witness
target first and then the others successively, retaining survivors.
Excluding previously selected targets changes the bounds negligibly.
Union over choices of the witness target proves (2).

**Defect choices.** Consider d disjoint pairs, designating one target
per pair. Assume each designated target has a chosen W meeting the
κ_{2d} m isolation requirement. For any sets of at most h positive
levels per target, the probability of these conditions, all ties and
all designated defects in their sets is at most

    C_d b^(−d) (h/b)^d + superpolynomial error.                 (3)

The same estimate holds when asking the designated defects to
equal their respective partners' positive defects, with h=1.

For details, split the paired positions at the tested size among
degree and defect groups, one of each per pair. In a defect group
keep a bit if one option is empty everywhere and the other gives
at least two rows at its designated target only, tested against
the base. Remove positions involved in rows through two different
option positions anywhere in the list. These tests precede reading
the bits. As in PW §1, potential interfering rows number O_d(ε²m)
with superpolynomial reliability, and degree groups retain Ω_d(m)
bits. The constants for the interference bound are uniform as ε
decreases.

Equivalently draw the final sample first, place it uniformly, and
draw unused options off it. We choose the witness
by **letter** sets of rows, in a fixed ordering of the group, so
it is independent of the placement. The avoidance proof above
works for either convention and we use this letter convention
throughout. A positive fraction of each defect group consists of
isolated witness members with superpolynomial reliability on the
stated conditions, by hypergeometric concentration. A positive
fraction of those receive alternatives empty even relative to the
entire sample, by the joint zero-pair law and concentration in
PW §1, discarding O_d(m) repeat exceptions. Each witness member
occurs on at least two circuit rows. Choose ε small enough that
discarding interfering positions still leaves ≥δ_d m switched-on
coordinates per group whose removal strictly decreases defect.
Indeed deleting a witness letter removes a nonzero coordinate of
the dependence space. These probability bounds are unconditional
bounds on failure intersected with the hypotheses.

Expose everything except retained bits. Each designated defect
is a nondecreasing function of its own defect bits alone, as rows
are added and the other groups cannot affect it. Partner defects
are fixed. For one level r the expected number of downward pivotal
bits on that level is at most the expected number crossing the
boundary of g=1{Δ≥r}. For independent fair bits B_i the latter is

    E[g Σ_i (2B_i−1)] ≤ √(number of bits)

by conditioning on the other bits and Cauchy–Schwarz. Thus having
≥δ_d m pivots at one level costs O_d(1/b). Multiply across groups,
sum over levels, then enforce ties with degree bits. This proves (3).

## 2. Short intervals and global densities

Take a fixed interval I=(x,x+u] with 0<u≤1 and a positive integer d.
We claim

    E ν(I)^d ≤ C_d u^d.                                         (4)

By PW §§2–3 the left side is the limiting probability that d
onsets lie there given all ties at m on uniform disjoint pairs.
There is no fixed endpoint atom by PW. Equation (3) of PW moves
these ties to k(x+u) at o(1) cost after normalization, using the
two hit tests at each endpoint.

At the upper size each pair has a positive defect at some target
whose defect was zero at the lower size. Its defect is at most
the number of rows added in that interval. With probability 1−o(1)
this is ≤C u b at all tested targets. Indeed D increments have
iid-model mean O(ub+1) and variance O(ub+1) by pairwise independence
of distinct sum forms, transferring the deviation bound to distinct
sampling as in PW §1. Expected new repeats are o(1). The increment
event is invariant under the degree choices spanning both sizes,
so the exception still costs o(1) given ties. Small circuits can
likewise be discarded. To discard violations of (2) under ties,
choose degree reserve ε so small that toggling all degree bits
changes isolation for fewer than κ_{2d} m witness members. Circuits
are unchanged and each bit touches at most three letters on a row.
Consequently if any orientation fails the isolation test, every
orientation fails with the doubled threshold. The former existence
event is invariant, and the latter has probability o(1) by (2).
The degree atom bound thus applies. Now sum (3) over the 2^d
possible designations with h=floor(C u b), then divide by the tie
probability asymptotic to p^d. This proves (4), with constants
independent of the fixed x,u.

On any unit interval of the integer partition take dyadic histograms
of ν, dividing each cell mass by its length. Equation (4) bounds
their expected integrated d-th powers by C_d for d≥2. They form
a martingale on the product of the random-measure space and the
unit interval, revealing ν and successive dyadic cells. L^d
convergence gives a density f matching all dyadic masses almost
surely. Uniqueness and a countable intersection allow all integer
d and intervals at once.

For global integrability, EW §1 bounds both limiting single-target
tails at distance M by O(M^(−2)) for large M, with a negligible
small-circuit correction. The same upper bound for the mean ν
outside [−M,M] follows by the two-target union bound and the degree
bits at m spanning the two endpoints. The hit tests are invariant,
and the degree atom constant can be chosen independently of fixed M
since the O(Mb) extra positions cost o(m) interfering rows at fixed
M. For 1<r<∞ choose an integer d>2r−1 and θ=(d−r)/(d−1)>1/2.
On each unit interval J, Hölder on the product space gives

    E ∫_J f^r ≤ (E ν(J))^θ C_d^(1−θ).

These bounds sum over J. The r=1 claim follows by total mass.
Intersecting the integer results and interpolating gives all finite
orders simultaneously. Hölder's inequality on an arbitrary interval
now proves the asserted sample regularity.

## 3. Uniform control of equal positive defects

Write V(k) for ties with T_e≤k. The loss L(k)=V(k)−X(k) counts
ties with equal positive defects. We show uniformly in the window

    Pr(L(k)>η A) = O_η(log² b / b²)                             (5)

for each fixed η>0. The improvement over a first moment is needed
to sum over O(b) sizes.

Expand L² into ordered pairs of pairs. Overlaps cost at most
O(N³)/A²=O(b^(−2)) after normalization. On disjoint pairs designate
the first target of each. Terms with a small circuit at a designated
target cost O(1/m) after normalization, by invariance and the two
degree atoms. If both designated witnesses satisfy (2)'s isolation
requirement, (3) with h=1 costs O(b^(−2)) after normalization.

For the remaining terms let B count ordered disjoint pairs of
ties on four distinct targets failing the isolation requirement
at any chosen large witness. We claim

    E(B/A²)² = O(log² b / b²).

For eight distinct targets, expose degree choices on all four
pairs. The event that both four-target lists can fail under some
common orientation implies both fail with doubled thresholds under
every orientation, as in §2. The first event is invariant under
the bits. Conditional on the sample, two independent lists each
fail the relaxed test with probability O(log b/b) outside the
superpolynomial sample exception of (2). Conditioning the lists
to be disjoint costs a bounded factor. The four degree atoms now
give the claim for these terms. For seven distinct targets the
combinatorial factor N^7/A^4 is O(1), and the first two ties alone
cost O(1/b²). Six or fewer cost O(N^6/A^4)=O(b^(−4)) even ignoring
ties. Hence Markov on B² and on the other nonnegative contributions
to L² proves (5).

## 4. Uniform control of changing ties

For each k in the window compare V(k) with the sum using ties at m,
keeping the same hit test at k. We bound the fourth moment of the
difference divided by A. Overlaps of four pairs cost O(b^(−2)) as
above. With seven targets use two disjoint ties after expansion,
possibly at different sizes, via PW §1.

Here is a uniform bound for the signed D increment at any pair
between m and k. With superpolynomial reliability it is at most

    C_K √b log³ b

in absolute value. Expose letters from the earlier prefix to the
later one. At each step the new D count at a sum t is the number
of old distinct pairs completed by the new letter. Conditional
on j old letters its mean is

    [binom(j,2) − 3D_t(j) − R_t(j)]/(N−j).

The subtractions count pairs completed by an old letter. A double
contributes its single distinct pair. Stop before a step if any old
pair-sum multiplicity exceeds log² m, or a tested row count exceeds
C m. The probability of stopping is superpolynomially small by
DD §1 and the matching tail. Before stopping the signed conditional
mean is O(m/N), the increments are O(log² m), and Azuma on O_K(b)
steps proves the bound.

For eight distinct targets use common degree choices over the
window. After fixing everything else, the hit tests are fixed and
the four tie differences depend on independent groups of bits.
Their **signed conditional means** multiply. If repeat marks at
the pair did not change, the absolute conditional mean is at most

    (C/b) min(1, |G(k)−G(m)|/b)

by the successive binomial mass bound, where G is the signed D
difference. With changed marks use C/b. Both increments and mark
changes are invariant. Given the permutation only O_K(bm) sums
can receive new doubles or constants, by counting the new repeated
triples. Thus for random distinct targets the probability of changes
in any specified j of the four pairs is O_K(b^(−j)). Combining
these bounds, the normalized fourth moment is O_K(log^12 b / b²).
The signed expansion is important here, since an individual tie
may be lost at the very next step.

A union bound using this estimate and (5) gives uniform o_P(1)
error after normalization. Replacing the denominator A in the
frozen sum by Y(m) costs at most |Y(m)/A−1| on Y(m)>0, and the
zero case is negligible by DD §3. This proves (1). Weak convergence
of measures to an atomless law implies uniform convergence of cdfs.
Applying the continuous mapping theorem at the almost surely
atomless random limit proves the functional assertions, since the
largest jump on compact intervals then vanishes in probability.

## 5. A scalar concentration test and an obstruction

Set s(x)=1/2+arctan(x)/π. Let D_ind be the expected absolute
difference of two independent draws of s((T_e−m)/b) conditional
on a tie at m, using independent permutations. Let D_same use a
single permutation and two uniformly chosen disjoint pairs,
conditional on both ties at m. Then

    D_ind − D_same → 0

is necessary and sufficient for X(k(x))/A to concentrate about
its mean uniformly in probability on each compact interval.
Indeed along any extracted subsequence, PW §3 gives the limit
of the difference as

    2 ∫ Var(F(x)) ds(x).

To see this, absolute distance on [0,1] integrates the indicator
of separation by a threshold. Independent draws give separation
probability 2 E F(x) (1−E F(x)), and draws independent conditional
on ν give 2 E[F(x)(1−F(x))]. The integral vanishes precisely for
a deterministic cdf by continuity and a countable dense set.
Apply functional convergence and PW's locally uniform convergence
of expectations, then the subsequence principle. Concentration
does not itself require uniqueness of the mean across subsequences.

For a limitation of these results, consider a hypothetical random
measure normal with random center H and fixed variance 1, where H
is standard normal. Compare the deterministic normal law of variance
2 and mean zero. They have the same mean measure and satisfy the
density, tail and interval bounds here. Both also admit all PW §3
diagonal smoothing representations. Indeed for d draws the covariance
is respectively Id+11ᵀ and 2 Id, with 1 the all-ones vector. PW's
common variance is

    σ_d² = c(1−1/a)/(exp(d a² c²)−1),   a>1.

Since d σ_d² ≤ 1/(a² c)<1, subtracting σ_d² 11ᵀ leaves positive
covariance in both cases, giving the required independent Gaussian
component. Yet only the deterministic example passes the scalar
test. These are abstract probability models. They demonstrate the
need for information on dependence across sums beyond those bounds,
without asserting that either occurs as a triple-fiber limit.

## 6. Finite checks

Run `sh replay.sh` with C++17, GMP C++ headers and UBSan.
[check.cpp](check.cpp) reuses the exact integer elimination from PW.
For N=17 it enumerates every subset, obtaining every target by cyclic
translation of the sum-zero computation since three is invertible.
It checks the gap and loss identity and totals the squared loss
and its ordered disjoint contribution by subtracting pairs sharing
a vertex of the graph of lost ties. At sum zero it also traverses
every deletion and independently compares threshold crossing counts
to the signed cube sum from §1 at every level. [check.txt](check.txt)
records 40 active thresholds, including 37 where the level inequality
is strict. These are finite identities, with no estimate of the
asymptotic concentration statistic.
