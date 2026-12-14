# Two scales for triple-profile rank gaps

Let N tend through primes, k ~ c√N for fixed c>0, and A be a uniform
k-subset of Z/N. At sum t take all unordered triples from A allowing
repetition. Record the counts (D_t,R_t,C_t) of distinct-letter triples,
doubles and constants. The matrix has one multiplicity row per triple,
with columns indexed by A. Write M_t for its row count, r_t for its
rational rank and Δ_t=M_t−r_t. Let Y count unordered pairs of different
sums with the same three counts, and X count those also differing in rank.

This continues [#8208, square-grid](https://github.com/isogeny-labs/crypto/pull/8208).
References to SG below are to that note. Put

    μ = binom(k,3)/N,    H = N/√μ,    γ = (k)_9/(72 N⁴),
    Q = Σ_{j≥0} (exp(−c²) c^(2j)/j!)²,
    h(z) = [z−3+(3+2z) exp(−z)]/3,
    c_e = √(2z_e)/(1−exp(−z_e)) = 2.346830130… ,

where (k)_9 is falling factorial and z_e is the unique positive zero of h.

**Theorem.** For every c, Y/(NH) → Q/(4√π) in L². In L¹,

    X/(γH) → Q/(2√π)      if c < c_e,
    X/(NH) → Q/(4√π)      if c > c_e.

Above c_e we also have E(Y−X) = Θ_c(N²/k). In particular the fraction
of profile ties lost to equal ranks goes to zero in probability.
The low-density conclusion extends SG past the peeling fold 2.216036….
The two X scales differ by order k.

There is no universal limit for X/(NH) under k ~ c_e√N alone.
Take fixed constants approaching c_e from either side and use
k=round(c√N) in successively longer blocks of primes. Start each
block late enough for its fixed-c L¹ errors to be below the reciprocal
block index. Since γ/N→0 at fixed c and Q is continuous, this gives
limits 0 and Q(c_e)/(4√π) respectively. The rounded critical sequence
and its window remain open.

## 1. Exact limiting defect

Set λ=c²/2. Start p_0=1 and iterate

    z_i=λ p_{i−1}²,   p_i=1−exp(−z_i),   y_i=1−(1+z_i) exp(−z_i).

Write p₊ for the decreasing limit, the greatest fixed point. We claim

    Δ_t/k → max(0,h(λ p₊²)) =: L(c)

in mean and simultaneously for every t in probability, with failure
smaller than any inverse power of k for each fixed positive tolerance.

Here are concentration details used throughout. For a fixed target,
each site degree (number of incident rows) is bounded by a pair count
plus O(1), since repeated-letter rows through that site have bounded
number. At a specified pair sum the possible distinct pairs are a
matching, so the chance of ≥j sampled pairs is at most
(N/2)^j (k/N)^(2j)/j!. This works also after fixing a site's label
and using remaining pairs, with a bounded change in the constant.
Thus degree second moments are bounded, and maximum degree ≤log² k
except with superpolynomially small probability, also for any sample
of comparable size. On good ordered samples at Hamming distance d,
at most 2d log² k rows differ, comparing by site index. Hence M,
rank, defect and counts restricted by fixed index conditions have
polylogarithmic Lipschitz constants. So does the sum of squared degrees
since each differing incidence costs at most twice the maximum degree
in that sum. Extend each statistic f from good samples by
min_b [f(b)+Lip·dist(b,·)] over good b. The mean changes negligibly
by polynomial bounds. Exposing an ordered sample without replacement,
two next choices couple by transposition, at cost at most 2 Lip.
Azuma gives the claimed tails at scale k. All these facts allow union
bounds over polynomial lists. Also E M/k→λ/3 by translation symmetry.

### Lower bound from surviving rows

SG §3 proves local convergence at a uniform site to a tree with
independent Poisson(λ) child-pair counts. After i fixed parallel
rounds deleting sites of degree ≤1 and their rows, the limiting
expected site fraction is y_i. The expected surviving rows per
original site tend to λ p_i³/3. Indeed sum surviving incidences at
the root, using bounded second moments to pass to the tree. Repeats
contribute O(1) expected rows overall. By the Poisson identity
E[J f(J)]=λ E[f(J+1)], distinguish an inserted edge at the root.
It survives iff all three endpoints support it through i rounds,
each needing one other supported edge in the previous round.
The three branches are independent. Divide by three for rows.
Defect dominates surviving rows minus surviving sites by restriction.
Send i to infinity to get the claimed lower bound, using the fixed
point identity and nonnegativity.

### Upper bound from local least squares

Over the reals the rank is unchanged. The kernel in site coordinates
has dimension k−M+Δ. Its orthogonal projector has diagonal at o
equal to the reciprocal of the least squared norm of a kernel vector
with coordinate o equal to one (zero if infeasible). This follows by
projecting the coordinate vector and applying Cauchy–Schwarz.
Dropping all equations except those exposed out to depth i from o
increases this reciprocal weakly. The resulting bounded statistic
converges in expectation by the same local tree law.

On the tree the reciprocal W_i starts at 1 at depth zero and obeys

    W_{i+1} = (1 + Σ_pairs 1/(W_i' + W_i''))^(−1).

Indeed the child values must sum to −1, with quadratic costs equal
to their squares divided by the respective child reciprocals.
On one infinite tree these reciprocals decrease to W, with 1/0=∞
and 1/∞=0. Finite branching gives the same recursion at the limit.
If a=Pr(W>0), each child pair must contain a positive message, so
a=exp(−λ(1−a)²).

On W>0 sum W/(W'+W'') over pairs to obtain 1−W. Set the sum to
zero otherwise. Poisson insertion gives its expectation as

    λ E[ 1{W₀>0, W₁+W₂>0} W₀/(W₀+W₁+W₂) ]
      = (λ/3) (3a²−2a³).

Here W₀ is the root before insertion, independent of the two new
child messages, all three iid. Take zero on a zero denominator.
Summing the three symmetric numerators gives the denominator exactly
when at least two messages are positive, and zero otherwise.
Averaging the projector diagonal and taking depth to infinity gives

    limsup E Δ/k ≤ λ/3−1 + a − (λ/3)(3a²−2a³)
                 = h(λp²),     p=1−a.

This p is a fixed point. Positive fixed points correspond to
λ=z/(1−exp(−z))². Its derivative has the sign of
3h'(z)=1−(1+2z)exp(−z), negative then positive with one positive
turning point by strict convexity of exp(z). Since h(0)=0 and
h tends to infinity, the maximum over fixed points is precisely
L(c), positive exactly above c_e. This proves the claim.

## 2. Thinning below the excess threshold

Fix c<c'<c_e. First draw K=round(c'√N) letters and then retain a
uniform k-subset. For each sum in the larger sample let d be the
dimension of its row-dependence space, i.e. Δ. For d>0 the number
of minimal dependent row sets (circuits) is at most

    binom(M,d−1).

Indeed on the d-dimensional space, imposing zero on all coordinates
outside a circuit leaves a line by minimality. Select d−1 independent
coordinate restrictions defining that line. Its support recovers the
circuit. There are no circuits if d=0.

For any fixed α>0, a circuit using ≥αk letters survives with probability
at most (k/K)^(αk). Every circuit after thinning was already minimal
on its own rows before thinning, since removed columns were zero there.
Simultaneously M≤Ck and d≤ηk except with superpolynomially small
probability by §1, for suitable C and arbitrarily small fixed η>0.
The log count per sum is at most kη log(eC/η) for small η. Choose η
so this is below half the limiting exponential cost per k times k.
A union bound excludes all such circuits at every sum with
superpolynomially small failure.

Now take α from SG §2. Its affine basis size is at most the number
of sites. Thus the expected number of dependent targets without a
grid is O_c(1), including at most N on failure. This is the only
input from the subcritical peeling estimate in SG §4. Specifically
the grid count and weighted count there still converge after division
by γ in L² to 1 and Q/(2√π), and its equation (3) replaces the
profile partner count by its local prediction at cost o(γH) in L¹.
Nongrid dependent targets cost O(N), and the same dependent-partner
discard applies since the expected total dependent count is O(γ).
This proves the first X law.

## 3. All profile ties

SG §1 gives for two different targets the probability of equal
profiles asymptotic to Q/(2√(πμ)). For two disjoint pairs it gives
the square of this expression by the two-edge forest law. In detail,
each normalized degree difference has limiting variance two, with
density 1/(2√π) at zero, and the double marks are independent
Poisson(c²). Summing over bounded matching marks suffices since
their unrestricted local mass converges to the total Gaussian
density, exhausting the tail as the cutoff grows. Constants can
be ignored at this scale by fixing their single letter, at cost
k/N times the same order local bound (SG §1). The O(N³) overlapping
terms in the second moment are negligible even bounded by one.
This proves the stated L² limit for Y.

## 4. Two simultaneous atom bounds above c_e

Fix t≠w. For c>c_e we show uniformly in integers u,v that

    Pr(D_t−D_w=u, Δ_t−Δ_w=v) = O_c(1/k).

By affine symmetry of the letters the probability is identical for
all ordered distinct targets (sums transform by s ↦ as+3b). Thus
we can fix t and choose w uniformly off t, independently of sampling.

### Many possible increases

Take m=floor(εk), n=k−m, and expose a uniform ordered base B of n
letters. All positive lower bounds below can be chosen uniformly
for sufficiently small fixed ε, as (1−ε)c stays above c_e.
For a missing letter x the increment Δ_t(B+x)−Δ_t(B) is nonnegative
and nondecreasing under base enlargement avoiding x. Embed columns
in the full group. The rows introduced through x on the smaller
base give at most the same rank gain against a larger span, and
each additional row can only increase defect weakly.

Let P be the missing letters giving a strict increase. With
superpolynomially small failure |P|≥bN for some b>0. Indeed by §1
the final defect is ≥δk and the sum of squared site degrees ≤Ck
with that reliability. Each step increment in the ordered exposure
is bounded by the final degree of the revealed site. Cauchy–Schwarz
therefore forces at least δ²k/C strictly positive steps. By Azuma
the sum of their conditional probabilities is at least half this
except with exponentially small additional failure. By monotonicity
every earlier positive option either lies in B or belongs to P.
The sum is at most k(|P|+k)/(N−k), proving the assertion.
Uniform constants follow also by using a fixed shorter prefix for
the defect lower bound and the full sample for the degree bound.

### Avoiding the second target

Write F(s) for the number of distinct unordered base pairs of sum s,
Z(s)=1{F(s)=0}, and B_j(q)={x:F(q−x)=j}. Each of

    B₀(t) ∩ B₀(w),      B₁(t) ∩ B₀(w)

has size ≥b₁N for a constant b₁>0 with superpolynomial reliability.
Indeed SG §1 gives independent Poisson marks of mean (1−ε)²λ at
two distinct shifts, so the limiting proportions in expectation
are positive. Changing one letter changes O(k) pair sums. The
transposition bound of §1 gives exponential tails for fixed
proportion errors, also for the density of Z.

For P ∩ B₀(w) we need a different estimate because P depends on B.
With normalized Fourier coefficients on Z/N,

    max_{ξ≠0} |Ẑ(ξ)| = O(√(log k/k))

except with probability O(k^(−5)). Indeed each has mean zero by
translations of B (sums shift by twice the translation) and change
O(k/N) per letter. Apply the same concentration to real and imaginary
parts and take a union bound. Conditional on B, the proportion in
P ∩ B₀(w) is the normalized convolution of its P indicator with Z.
Over all w its mean is (|P|/N) times the density of Z, and its variance
is at most the squared displayed maximum by Parseval. Hence outside
probability O(log k/k) over B,w this intersection too has size ≥b₂N
for some b₂>0. Excluding w=t changes this bound by at most a factor
N/(N−1).

From all three sets remove B and every option creating a repeat row
through itself with just B at either target. These cost O(k) labels
by solving 2x+y=q, x+2y=q or 3x=q. Denote the remaining sets in
display order by U,V and the third by T. On T at least two new
distinct-letter rows at t are necessary, since a single row with
a new column is independent. In particular the sets are disjoint.

### Independent choices

Draw 2m distinct options off B in order and group into m pairs.
Choose one per pair by independent fair bits, giving a uniform final
sample. Before revealing bits, flag pairs of type (V,U) in the first
half and (T,U) in the second. Given the corresponding size bounds,
each family has ≥ρm flags for some fixed ρ>0 except with exponentially
small probability, by the conditional expectation from sampling
without replacement and transposition concentration. The first
family needs only the U,V estimates.

Delete flags touching any potential row at t or w using options
from two or more different pairs, considering all options together.
For each target the expected number of these rows is O(m²k/N)
by translation symmetry on the full ordered list, repeats included.
This restricted count concentrates by §1. Choose ε sufficiently small
so the expected total is below ρm/12, then with superpolynomial
reliability at most ρm/2 flags are deleted, since each row touches
at most three. These unconditional bounds do not condition on flags.

Expose all unflagged bits. Switching U to V adds exactly one t row
with a private column, leaving both defects and the w rows unchanged.
Switching U to T strictly increases the t defect by monotonicity on
the base with all other choices included, with no change at w.
Thus the defect difference is independent of the V bits and each
level set on the T bits is an antichain. Sperner's theorem bounds
its fair mass by O(k^(−1/2)) when enough T flags remain. Conditional
on the T bits, the degree difference has a shifted binomial law
from the V bits, giving another O(k^(−1/2)). Failure of the V supply
is superpolynomially rare. Failure of the T supply alone costs
O((log k/k)/√k) using the V bound. This proves the joint estimate.

## 5. Equal-rank loss and checks

On a profile tie equal ranks mean equal defects. Section 4 therefore
gives E(Y−X)=O(N²/k), proving the second X law by §3.

For the matching lower bound, both D and rank have variance O(k)
at a fixed sum. In the exposure martingale couple two choices by
transposing them throughout the remaining draw. The change is at
most the incident row counts at the affected indices in the two
lists. If both choices occur the statistics agree by permutation,
otherwise only the current index changes. Jensen and the bounded
unconditional degree second moments in §1 bound each expected
squared martingale increment by a constant. By translation the
means are common across targets. Windows of width O(√k) around
both means and bounded R capture at least N/2 targets in expectation
by Chebyshev and E R=O(1). Since C≤1 this gives O(k) joint categories
of profile and rank. Cauchy–Schwarz and Jensen on their occupancies
give Ω(N²/k) unordered collisions after removing the diagonal.

Run `sh replay.sh` with C++17, GMP C++ development headers and UBSan.
[check.cpp](check.cpp) bisects the fold and excess equations and
independently enumerates all triples at sum zero on uniform samples.
It computes exact rational rank by integer elimination with gcd
normalization, verifies the peeling lower bound and compares last
insertion increments on two nested bases in every trial. In
[check.txt](check.txt) the limit uses nominal c, the two mean ratios
use rounded k, and positive_last counts strict defect increases.
The samples illustrate finite-size effects only. They give no error
rate for the asymptotic theorem. At c_e the thinning proof loses
its fixed slack and the switching proof loses its linear supply.
Neither argument locates the finite-size transition.
