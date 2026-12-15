# A fourth-root window for triple circuits

Let N tend through primes. Take a uniform permutation of Z/N and use
its first k letters. For a sum t, form all unordered triples with
repetition of that sum, one multiplicity row per triple. A circuit
is a minimal rational dependence of rows. Its size here counts the
distinct letters involved. Let E_t denote existence of a circuit
using at least α√N letters, for a sufficiently small **fixed** α>0.
Write T for its first occurrence at one prescribed t, m for the
least k with Pr(T≤k)≥1/2, and b=N^(1/4). By translation these laws
are common to all t. The event persists because existing rows
only gain zero columns.

We use [SG, #8208](https://github.com/isogeny-labs/crypto/pull/8208)
and [DD, #8209](https://github.com/isogeny-labs/crypto/pull/8209).
Let c_e=2.346830130… be DD's excess threshold.

**Window theorem.** We have m ~ c_e√N. Every pair of distinct fixed
quantiles strictly between zero and one is separated by Θ(b).
The centered laws (T−m)/b are tight. Every weak limit along a
subsequence is the convolution of a probability law with a centered
Gaussian of strictly positive, explicitly specified variance.
In particular it has a positive smooth density on the entire line
and unique median zero. The same statements hold for first dependence
of any size, with median differing by o(b).

**Consequences for profile ties.** As in DD, write D,R,C for the
counts of three-distinct, double and constant triples. The defect Δ
is total row count minus rational rank. Let Y count unordered pairs
of distinct sums with matching (D,R,C), X those also differing in
rank, and Y₀₀ the matching pairs with both defects zero. Put

    μ=binom(k,3)/N,    H=N/√μ,   γ=(k)_9/(72 N⁴),
    Q=Σ_{j≥0} (exp(−c_e²) c_e^(2j)/j!)².

Throughout k ~ c_e√N we have

    E|X − (Y−Y₀₀)| = O(N²/k),      Y/(NH) → Q/(4√π) in L².

Thus the only leading loss comes from two independent row sets
(both have full row rank). More precisely,

* If (k−m)/b → +∞ then X/(NH) → Q/(4√π) in L¹.
* If (k−m)/b → −∞ then X/(NH) → 0 in L¹.
  Already for m−k ≥ b log⁴ k the sharper SG law
  X/(γH) → Q/(2√π) holds in L¹.
* On every fixed window |k−m|≤A b both E X and E(Y−X)
  are Θ_A(NH). These are expectation bounds.

## 1. Center and tails

Choose α from the small-support bound SG §2, reducing it to work
for k in a compact neighborhood of c_e√N in ratio. One can simply
apply the bound at the largest size and use monotonicity of witness
presence. At one sum the probability of any circuit smaller than
α√N is O(1/k). Indeed over all sums the expected grid count is O(k)
and the expected nongrid witness count O(1), and affine basis size
is at most support size. Divide by N by symmetry. DD §2 excludes
large circuits below any fixed subcritical ratio sufficiently near
c_e. DD §1 gives linear defect above any fixed supercritical ratio,
so m ~ c_e√N and likewise for all interior quantiles.

For two sizes k and k+s near this ratio, delete s uniformly random
letters in succession from the larger sample. While E_t holds,
a deletion drops defect by at least one with probability ≥ρ for
some constant ρ>0. Indeed removal of any letter on a witnessing
circuit kills at least one coordinate that is nonzero on the
row-dependence space, and the remaining space embeds by zero
extension. Coupling with independent uniforms until E_t fails
and using a binomial lower tail gives

    Pr(T≤k) ≤ Pr(Δ(k+s)≥ρs/2) + exp(−Ω(s)).                (1)

DD §5 gives Var Δ=O(k) via bounded second moments of incident counts.
At size m−1 the probability of zero defect is ≥1/2−O(1/k).
Hence E Δ(m−1)=O(b) by the variance bound.
Adding one letter costs bounded expected
incident count, so E Δ(m)=O(b) too. Taking the upper size m in
(1) bounds the left tail at distance s by O(b²/s²) for s≫b.
Taking lower size m gives probability ≥1/2−exp(−Ω(s)) of defect
≥ρs/2 at m+s. The variance bound applied to two independent copies
therefore gives Pr(Δ(m+s)=0)=O(b²/s²), bounding the right tail
up to O(1/k) for small circuits. Monotonicity extends tightness
beyond the neighborhood considered here.

For s≥b log⁴ k on the left, DD §1 gives superpolynomial decay
in (1) with upper size m. Specifically the good-list extension
for Δ is O(log² k)-Lipschitz and its mean differs negligibly.
The tail is at most exp(−Ω(s²/(k log⁴ k))) plus superpolynomial
errors. Union bound over all sums and apply SG §§2,4 just as in
DD §2 to obtain the sharp small-scale law. This uses only the
absence of large circuits and the fixed limiting ratio for local
estimates.

## 2. Smoothing by isolated letters

Fix any a>1 and take a uniform set of L=floor(a m) letters.
Let U be the number incident to at least one row at t. By SG §3,

    U/L → q=1−exp(−a² c_e²/2) in probability.

Indeed the one-step tree gives the mean, and the isolation count
concentrates by the good-list method of DD §1 since only changed
rows affect the count. Independently order the U incident letters
and the L−U isolated letters, and interleave uniformly. The resulting
prefix has exactly the desired law. Given the set and incident
order, let J be the first incident prefix witnessing E_t or U+1
if none. The isolated letters cannot affect the event. Consequently

    Pr(T≤k | set, incident order) = Pr(Hyp(L,U,k)≥J),

where Hyp counts incident letters drawn without replacement.
Write q_L=U/L, B_N=(J−m q_L)/(b q_L), with arbitrary convention
when U=0. For k=floor(m+xb), the hypergeometric mean is k q_L
and variance k q_L(1−q_L)(L−k)/(L−1). Therefore for fixed x

    Pr(T≤k) = E Φ((x−B_N)/σ) + o(1),
    σ² = c_e (1−q)(1−1/a)/q.                              (2)

Here Φ is the standard normal cdf. The normal approximation is
uniform in the threshold J. For clarity, on sequences with U/L→q,
Stirling's formula in binom(U,j) binom(L−U,k−j)/binom(L,k)
gives the normal density divided by the standard deviation with
relative error o(1) on every bounded standardized interval. The
linear terms cancel, the quadratic term is minus half the squared
standardized distance up to o(1), and cubic errors are O(L^(−1/2)).
Chebyshev removes the tails. This gives uniform cdf convergence
and the random-parameter assertion by boundedness.

Tightness from §1 and (2) imply tightness of B_N by testing x=±M
and using Φ(0)=1/2 on the corresponding tails. Extract a further
weak limit of B_N on any convergent subsequence of (T−m)/b.
Equation (2) proves the convolution claim. Strict positivity and
continuity force convergence of each interior quantile along this
subsequence, including the median. Compactness now gives both
bounds on all fixed quantile separations. At each bounded x the
first-dependence cdf differs by O(1/k) by §1, so the same argument
gives the median comparison and common limits. In particular the
onset probability stays uniformly away from zero and one on each
fixed centered window.

## 3. A local bound even with sublinear defect

We prove for t≠w

    Pr(D_t=D_w, Δ_t=Δ_w, E_t) = O(1/k).                    (3)

Affine symmetry allows w uniform off t. We replace DD §4's
linear-defect assumption by a supply of letters removable from
a large circuit. First we show that many of them miss w.

### Avoidance on an adaptive set

For a uniform sample A write Z(s) for the indicator that no
distinct pair of A sums to s and z for its spatial mean. Then z
is bounded below by a positive constant except with exponentially
small probability by the SG pair law and transposition concentration.
For any subset S of A selected using A and t, of size ≥α√N,
the average of Z(w−x) over x in S has conditional mean z over
uniform w including t. Its conditional variance averaged over A
is O(1/√k), even restricting to samples where S is defined.

To see this, write

    C_A(d) = N^(−1) Σ_s Z(s) Z(s+d) − z².

The diagonal terms cost O(1/k). Bound the off-diagonal variance
contribution by the sum of |C_A(x−y)| over **all** different
ordered sample letters divided by α²N. For fixed nonzero d the
mean of C_A(d) is O(1/N) by dilation symmetry and Σ_d C_A(d)=0.
Changing one letter costs O(k/N), hence the mean absolute deviation
is O(1/√k) by the transposition martingale. Conditional on two
specified ordered sample letters, the sample couples to a fresh
one by at most two swaps to force their values. Thus the same
absolute estimate holds with d their fixed difference. Summing
proves the variance bound.

Take S the support of a deterministic witnessing circuit on E_t.
Chebyshev shows that except on E_t samples and w of joint mass
O(1/√k), at least ηk members have Z(w−x)=1 for some fixed η>0.
Discard members incident to a repeat at w. The number discarded
has bounded expectation by translation over w and the O(k²)
possible repeated triples, so losing half costs O(1/k). All
remaining members are isolated at w. Omitting w=t is harmless.

### Two families of bits

Use the paired options of DD §4 with a base of k−h letters and
h=floor(εk) pairs, for sufficiently small constant ε. For each
option count rows through it on the base plus that option alone.
Call it empty if neither target receives a row. In the first half
flag pairs with one empty option and the other giving just one
distinct-letter row at t and nothing at w. In the second half
flag pairs with one empty option and the other giving at least
two rows at t and nothing at w. Orient both types toward the
nonempty option. Remove flags touching potential rows at either
target using options from two different pairs. All flags are
determined before reading the fair choices. As proved in DD §4
there are Ω(h) surviving first flags except with superpolynomial
failure. The number of potential interfering rows is O(ε²k)
with the same reliability, with constant uniform for small ε
by the row expectation and concentration there.

Call a second flag pivotal at a bit vector if on and switching
it off strictly decreases Δ_t. On E_t there are ≥δk such flags
except on an event of unconditional probability O(1/√k), for
some fixed δ>0. To verify the assertion, equivalently first
draw the final sample A in random order, assigning the last h
positions as chosen options, then draw the unused alternatives
uniformly off A and randomly orient each pair. By avoidance and
hypergeometric concentration, Ω(h) chosen second-half options
are witnessing letters isolated at w, except for the stated
error. A positive fraction receive unused alternatives empty
even relative to A, with exponentially small additional failure.
Indeed the two zero-pair sets for A have intersection of positive
density with exponential reliability by DD §4, and O(k) repeat
exceptions and sampled letters can be removed. Use sampling
without replacement on the remaining alternatives. All constants
in these Ω(h) bounds are uniform for small ε. After discarding
at most three positions per interfering row a positive fraction
remains. Each such chosen letter is on at least two circuit rows
by cancellation, all its rows use only itself and the base, and
its alternative adds nothing. It therefore yields a surviving
pivotal second flag by the deletion argument of §1.

### Localizing both differences

Expose nonflagged bits. First flags affect no circuits or defects
since each adds only a row with a private column. In particular
E_t and the pivotal count are invariant under these bits.
The exceptional event E_t with fewer than δk pivotal flags thus
costs O(1/k) after imposing degree equality, by the independent
first-flag binomial atom bound O(1/√k), allowing the negligible
failure of the first supply.

On the second bits Δ_t−Δ_w is nondecreasing since w is untouched
and each switch just adds t rows up to relabeling columns.
For any nondecreasing function on fair bits and a fixed level,
the expected number of downward pivotal coordinates times the
indicator of that level is O(√h). Indeed on that level each
such coordinate crosses the boundary of the increasing indicator
f of being at least the level. For bits B_i the expected count
of on-coordinates crossing this boundary equals

    E[f Σ_i (2B_i−1)] ≤ √h

by conditioning on the other bits and Cauchy–Schwarz. Hence level
zero with ≥δk pivotals costs O(1/√k). Applying the independent
first-flag degree atom once more proves (3).

## 4. Counting and the centering problem

On matching profiles, ranks coincide exactly when defects do.
Equal positive defects without E_t cost O(1/k) per pair by §1,
and (3) handles the rest. This proves the asserted approximation
by Y−Y₀₀. DD §3 gives the Y law. By SG §4 equation (3), the
number of partners of a fixed sum has second moment O(H²).
Thus all ties touching a class of sums of marginal probability
o(1) contribute o(NH) in expectation by Cauchy–Schwarz. Apply
this to positive or zero defect on the respective outer sides
of the window, using tightness and the small-circuit bound.

In a bounded window either class has probability bounded below.
For each class separately truncate D to a sufficiently large
O(√k) window about μ and R to a sufficiently large constant,
using DD §5 and the bounded double mean. Since C≤1 this leaves
Ω(N) expected members in O(√k) profile categories. Jensen and
Cauchy–Schwarz give Ω(NH) expected within-class ties. For zero
defect these count toward Y−X. For positive defect only O(N²/k)
are lost in expectation by (3) and §1. This proves both bounds
without assuming independence of circuit events across sums.

For r=round(c_e√N) the unknown displacement is m−r=o(√N).
Equation (2) gives an alternative centering criterion. With
L=floor(a r) define J and q_L as before. Then

    m−r=O(b)  iff  (J−r q_L)/b is tight.

Indeed interleaving at sizes m+O(b) works equally with this L,
so (J−m q_L)/b is tight and q_L→q>0. More precisely,
J−r q_L=q_L(m−r)+O_P(b). This isolates the uncertainty in the
incident order. DD controls defect only up to o(k) at criticality.
Even its concentration around the mean leaves a possible bias
larger than b. The smoothing argument does not bound that bias
or prove uniqueness of the residual law. A limiting formula for
E X inside the window would also require the joint full-rank
probability at two sums conditioned on profile matching.

## 5. Independent checks

Run `sh replay.sh` with GMP C++ headers, C++17 and UBSan.
[check.cpp](check.cpp) uses the integer elimination routine from
DD, with independent subset enumeration and prefix sampling.
For N=17 it computes exact defect at sum zero for all 131072
subsets, checks deletion monotonicity and isolation, then verifies
the interleaving identity for every k≤11. For each 11-set it
enumerates subsets of incident letters and weights by the binomial
count of isolated completions. The total equals hits times
binom(17−k,11−k) by counting supersets. The second test inserts
rows at their last site via complement lookup and records the
first dependence in 201 nested samples per prime. Both tests use
**any** dependence. Small circuits can shift finite quantiles,
especially the early ones. [check.txt](check.txt) gives empirical
quantiles and offsets, with no inference of a limiting center.
