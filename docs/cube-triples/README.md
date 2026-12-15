# Triple gaps in the cube-root window

Choose a uniform k-subset of a finite abelian group G of order N.
Group unordered triples with repetition by sum. Two fibers form a gap
if they have the same counts of all-distinct, doubled and constant
triples but different rational ranks of the multiplicity rows. Let X
be the number of unordered gaps. Assume

    k ~ c N^(1/3),   μ = binom(k−1,3)/N → u = c³/6 > 0,
    H = 2G,   h = |H| ≥ 2,   B = |H[2]|,

with h and B fixed. The following formulas separate three effects.
Multiple arrivals in the same fiber affect the Gaussian itself.
Rare ties in the color counts change the mean on the fluctuation
scale. Even without ties, exceptional nine-letter grids contribute
to the variance while disappearing from the weak limit.

## Results

Put p=1/h². At parameter t let A and D be independent Poisson
variables of means pt and (1−p)t. Write π_j(t) for a Poisson(t)
mass and P_ab(t)=Pr(A=a,D=b). Define

    C(t) = exp(−2t) [I₀(2t) − I₀(2pt) I₀(2(1−p)t)] / (2h),
    I₀(2x) = Σ_{j≥0} x^(2j)/(j!)²,
    f_t(a,b) = [π_{a+b}(t) − P_ab(t)] / h.

Let g_t and m_t be the expectations of the forward differences
of f_t in the first and second argument respectively, evaluated
at (A,D). Define

    V(t) = Var f_t(A,D) + (3t/h²) [g_t² + (hB−1)m_t²],
    J(t) = (t²/2) Σ_{j≥0} π_j(t) π_{6+j}(t)².

All sums converge rapidly for fixed t. For bounded summands the
truncation error at total degree d is at most their supremum times
the Poisson(t) tail beyond d. The variance V(t) is positive since
f_t vanishes at (0,0) and is positive at (1,0).

**Limit theorem.** X/k² tends in probability to C(u), and

    (X − k² C(μ)) / k^(3/2)  →  Normal(0,V(u))

in distribution. Use the finite μ in the center. No speed of
convergence of μ to u is assumed.

**Actual moments.** Throw k independent balls into h equiprobable
bins. Let T₀ count unordered pairs of bins having equal occupancies,
including ties at zero. Set r(t)=2C(t)/h. Then

    E X = k² C(μ) + k² r(μ) E T₀ + O(k),
    Var X = k⁴ r(μ)² Var T₀ + k³ [V(u)+J(u)] + o(k³).

Use the exact multinomial variance of T₀ in the second line, since
replacing it by its leading approximation can obscure order k³.
Both moments of T₀ are finite sums with weights
k! h^(−k)/∏ n_i! over nonnegative counts summing to k.
For h≥3 a given tie has probability asymptotic to
√h/(2√(πk)). For h=2 it is zero at odd k and binom(k,k/2)/2^k
at even k. Thus centering at the true mean shifts the displayed
normal by −r(u) times the subsequential limit of √k E T₀.
At h=2 and odd k the normalized variance still exceeds the
Gaussian variance by J(u)>0.

The proof uses the setting and bounded-pattern estimates of
[#8194](https://github.com/isogeny-labs/crypto/pull/8194).
We give the changes needed when the mean number of arrivals
no longer vanishes. Constants in estimates may depend on h and
a compact positive interval containing μ.

## From fibers to a histogram

Work first with iid letters y_i. Color letter i by v_i=2y_i in H.
The distinct-letter event has probability 1−O(1/k). At root z
count triples of distinct other indices summing to 3y_z. Mark an
arrival good if all three colors equal v_z, mixed otherwise. Let
(a_z,b_z) count the two kinds. Group roots of color v by (a,b)
and also by total d=a+b, keeping both arrays in a vector F_v.
For two such vectors put

    Q(F_v,F_w) = Σ_d F_{v,d} F_{w,d} − Σ_{a,b} F_{v,a,b} F_{w,a,b}.

The zero-degree terms cancel. With N_v the color histogram, put

    Y = (1/2) Σ_v Q(F_v,F_v),
    R = Σ_{v<w} [N_v=N_w] Q(F_v,F_w),
    T = Σ_{v<w} [N_v=N_w].

The arbitrary order just counts each pair once. Let X_r count
actual gaps whose profiles contain repeated rows, and X_s the
remaining gaps. We show below that

    E|X_r−Y−R| = O(k),      E(X_r−Y−R)² = o(k³),
    E X_s = O(1),          E X_s² ~ k³ J(u).

Assertions about actual gaps use the distinct-letter law. The
first absolute bounds also hold uniformly conditional on a color
sequence. This stronger fact will control cross terms with T.

### Histogram estimates

Let F collect the h slices and let F* have entries k P_ab(μ)/h
and k π_d(μ)/h in each slice. Under iid sampling,

    ||E F − F*||₁ = O(1),       E||F−E F||₂⁴ = O(k²).

Given the root letter each triple arrives with probability 1/N,
of which fraction p is good (two colors freely chosen, third forced).
Intersecting distinct triples cost 1/N² by private letters.
The categorical Poisson replacement of
[#8193](https://github.com/isogeny-labs/crypto/pull/8193) with
O(k³) sites and O(k²) neighbors has error O(k⁵/N²)=O(1/k)
in total variation per root. This proves the mean estimate.

For the moment estimate, project to G/H, an elementary binary
group of size N/h. Every arrival is supported on a four-set with
zero projected sum. Let L_i count such sets through i. Its moments
of every fixed order are bounded. In an ordered list of sets through
i, each addition using fresh labels has at most three of them and
costs O(k³/N) summed over choices by one fresh pivot. Without fresh
labels there are boundedly many choices. Resampling i changes F in
norm by O(1+L_i+L_i') where the prime denotes the new sample.
Thus the Doob differences on revealing successive letters have
bounded fourth moments by conditional Jensen. To see the fourth
moment bound, expand ||S+d||⁴ for a partial martingale sum S
and its next difference d. The linear term has mean zero and
the remaining increment in expectation is bounded by
O(1+(E||S||⁴)^(1/2)) by Hölder. Induction gives O(k²).
The same argument applies to bounded scores summed over roots.

These bounds on resampling hold conditional on **any** color
sequence. Given colors the letters are independent on cosets of
G[2]. Their projections are uniform on cosets of a common subgroup
of size at least N/h². Hence any rank-j system of projected binary
equations costs O_h(N^(−j)) for fixed j, even after conditioning.

Expanding Y around F* gives the deterministic term k² C(μ)
by summing the squares of the Poisson masses. The signed quadratic
remainder is O(k) in L². The linear term is

    k Σ_z ( f_μ(a_z,b_z) − E f_μ(a_z,b_z) ) + O(k).

The O(k) uses the mean estimate. Thus it remains to analyze a
sum of bounded root scores.

## A central limit theorem for the score

For a fixed polynomial score in the binomial basis
binom(a,i) binom(b,j), each term selects i good and j mixed
arrivals at one root. Call this selection a star. We can drop
the constant term. Its edges are four-sets with their designated
root. Marks include the good or mixed test.

### Connected lists

Expand any fixed cumulant of the polynomial sum. Disconnected
collections of stars give zero by independence. In a connected
collection traverse the edges in touching order. For every product
of moments in the cumulant formula the first edge costs O(k⁴/N)
summed over labels. Each further edge with s fresh labels costs
O(k^s/N), since it imposes a projected equation with a fresh
pivot even within its own moment factor. An edge on old labels
costs at most O(1). There are only finitely many patterns at fixed
degrees and cumulant order. Hence all cumulants are O(k), so
those of order above two vanish after scaling by √k.

For the covariance, only order-k diagrams matter. In a joint
expectation each new distinct edge must meet the previous union in
exactly one label. Indeed one or two fresh labels already lose a
power of k. Before the first violation the distinct edges form a
tree of four-sets, each adding three labels. Any binary sum of
j≥2 of these edges has weight at least 2j+2, since each selected
edge after the first can cancel at most one previous position.
An old-label four-set different from them therefore imposes a new
independent equation and loses a factor N. The same bounds apply
to the product of expectations by using separate moment factors
(an equation independent globally remains so within its factor).

Same-root covariances per root converge to the polynomial variance
under (A,D) at t=u by the Poisson approximation and the L_i
moment bounds. For different roots in a tree, two stars without a
shared edge can touch in only one label. Their covariance vanishes
exactly. Conditional on that letter the two tests are independent
and each conditional probability is constant by common translation.
Two different roots can share only one edge. The product of separate
expectations then loses a factor N from repeating its constraint.

### Shared edge

For the joint expectation on a shared edge, condition on its four
letters. Every other edge adds three fresh letters. Its root test
has probability p/N for good or (1−p)/N for mixed, regardless of
the root letter. For a star with the shared arrival distinguished,
the remaining unordered choices give exactly the expected forward
difference in the limit. For example, distinguishing a good arrival
in binom(a,i) binom(b,j) leaves mean
(pu)^(i−1)((1−p)u)^j/((i−1)!j!) for i positive and zero otherwise.
Restrictions of disjointness among the finitely many fresh triples
do not change these limits.

On the shared edge the two marked positions are either both good
or both mixed. Per four-set the expected numbers of **ordered**
distinct pairs of marked positions are

    12h/(Nh³) good,     12h(hB−1)/(Nh³) mixed.

Indeed for two specified positions choose the first color v and
the second among B colors w with 2w=2v. The third color is free,
the last forced by the color sum 4v. Exactly h of the h²B lists
are monochromatic. Each compatible list and prescribed letter sum
2v costs 1/(Nh³). Multiplying by binom(k,4)/k and the two expected
differences gives the second term of V. Together with the same-root
term this proves the variance formula for polynomial scores, with
their own forward differences. The cumulant bounds and normal
moment determinacy give the Gaussian limit.

### Passing to the bounded score

Use the Newton expansion of f_u at (0,0) truncated after total
degree l. The coefficients are iterated forward differences.
Write e_l for the residual. It vanishes on a+b≤l and is bounded
by 1+3^(a+b), since a difference of order j is bounded by 2^j.
For fixed l the residual has polynomial growth. We do **not**
assume exponential moments for finite root counts.

For any residual e let D_i be the roots on projected four-sets
through i, including i itself. After deleting all arrivals using
index i (zeroing the root i), the score sum no longer depends on
letter i up to a constant. Its change on deletion is bounded by

    2 Σ_{z in D_i} M_e(a_z+b_z),    M_e(s)=max_{a+b≤s}|e(a,b)|.

Efron–Stein and Cauchy–Schwarz bound the variance of the residual
sum divided by k. After squaring and interchanging the sums this gives
O(E[W_z M_e(a_z+b_z)²]) for a fixed z, with
W_z=Σ_{i in D_z}|D_i|. Its second moment is bounded by the same
fresh-pivot count for connected lists of bounded length through z.
The bound is therefore O((E M_e(a_z+b_z)^4)^(1/2)).
At fixed l the latter moment converges to its Poisson counterpart
by polynomial growth and uniform moment bounds. Then let l grow.
The exponential majorant is integrable to every power under the
Poisson law and the residual vanishes pointwise. This also gives
convergence of the forward differences in the variance formula.
Replacing f_u by f_μ costs o(1) on the centered √k scale by the
same estimate and uniform convergence of the Poisson masses.
This proves the claimed score limit and variance convergence.
Conditioning on distinctness preserves them by the fourth-moment
bound for the bounded score and the O(1/k) collision probability.

## Exceptional comparisons

### Repeated rows and a single projected collision

Work on actual distinct assignments. When projections to G/H are
distinct, a target with a repeated row has a unique odd letter z
and is y_z+s for s in H. Its repeats are centered at the N_s
letters of color s. Its distinct triples exclude z. Discard targets
where two such triples intersect. Otherwise the triples have
disjoint supports. A triple with a noncenter has a private pivot
modulo the repeats. A triple entirely on centers forces
3s=v_z+2s by doubling its sum, hence s=v_z. In this case zzz is
present and the repeats span all center columns. Thus a dependent
fiber contains a constant, its defect is exactly a_z, and its
profile is determined by d=a_z+b_z and N_{v_z}. This gives Y+R.

The number of discarded targets has bounded second moment. Each
is witnessed by two projected four-set equations sharing two labels.
The expected count is O(k⁶/N²). For another witness the new column
rank is zero, one or two. Rank one allows at most two fresh labels
because the three nonzero column types each occur twice. Rank two
allows at most six. Thus the summed conditional extension cost
is bounded. Each discarded target affects O_h(k) comparisons.
Two or more projected collision pairs cost O(k⁴/N²) in probability
and the error is always O_h(k²). These cases give O(k²) squared
error in expectation.

One projected collision i,j occurs with probability O(k²/N)
after summing the pairs. This already suffices for O(k) first
absolute error, also conditional on any colors. For the second
moment put s=y_i+y_j in H. Remove the O_h(1) targets with odd
letter i or j and their two roots. For all remaining roots z
the additional row ijz occurs precisely at y_z+s. Ignore these
additional rows temporarily in the intersection test above.
Discard also targets where another distinct triple uses i or j.
Their number has bounded conditional second moment for a specified
projected coincidence. Indeed their projected four-sets use just
one of i,j (both would force another collision). After identifying
j with i these are bounded by twice the projected degree at i.
The intersection witnesses retained after this deletion avoid
i,j, so their previous bound applies.

The added row ijz is independent of the remaining rows at a
nondiscarded target, since neither endpoint is a center of color
s by distinctness. It changes every ordinary constant-containing
target of color s by the **same** increment in distinct count and
does not change the defect. Comparisons within that color are
preserved, including for degree zero. Targets without a constant
remain independent. Thus absent a tie of color counts the only
errors are the discarded comparisons. The probability of any tie
conditional on one specified projected collision is O(k^(−1/2))
by the remaining iid colors. Charging the full O_h(k²) error on
this exceptional intersection gives O(k^(5/2)) in second moment
after summing collision pairs. This proves the asserted estimates
for X_r−Y−R.

### The only leading circuit without repeats

For a dependent all-distinct fiber take a minimal rational
dependence. As proved in #8194, its triples have pairwise
intersection at most one, form a connected intersection graph,
use each letter at least twice, and number at least six. Write
r for their binary row rank. A connected basis has at most 2r+1
letters and its differences have binary rank r−1. We recall the
stronger support bound in #8194. No basis row can have two private
columns, since throughout the span these columns occur together.
This forces support at most 2r, with equality only for a cycle of
basis rows with one private letter each. In that case no other
weight-three vector occurs in their span for r≥4. The same paper
excludes r≤4 via the seven-point triple system.

For r≥8 take just an eight-row connected prefix (at most 17
letters). Otherwise take the full basis. Apart from r=5 with
nine letters, all these witnesses have expected count O(k^(−4))
by summing k^s/N^(j−1) for support s and basis length j.
Their second moment has the same order by the extension bound
of #8194. For precision, require no common letter in the prefix,
starting with a touching pair and a third touching row missing
their intersection. Given an intersecting second witness with
difference rank t on fresh columns, at most 3t labels are fresh.
For t=0 use the empty common intersection. For t=1 there are two
fresh row patterns, a repeated one having weight at most one.
A singleton pattern of weight three must meet the repeated one by
connectivity. For t≥2 traverse from an old letter. At most t+1
rows add fresh labels and each adds at most two. Thus extensions
cost O(1). Each target has at most O(k³) partners. These discarded
witnesses contribute O(k²) to the second moment of the count.
All these upper estimates also hold conditional on colors.

For r=5 on nine letters the only circuit is the six lines of a
3 by 3 grid, rows and columns. [grid.cpp](grid.cpp) verifies this
small lemma. Fix the first triple and introduce unused positions
consecutively, traversing connected independent bases. At each
step include an old position, enforce pair cancellation and reject
binary dependence. Every circuit belongs to the binary span of such
a basis. Include all other triples in that span compatible with the
basis, even if not compatible with each other. Reject lists not
covering each letter twice or with fewer than six rows. Full rank
modulo 101 certifies rational independence. In every remaining
case the entire list consists of two partitions into three triples
meeting across partitions in singletons. Of 7344 basis histories
192 pass this last test. These are enumeration histories, not a
multiplicity factor.

### Frequency, uniqueness and size of a grid contribution

There are (k)_9/72 grids, dividing by permutations of rows, columns
and transposition. A fixed grid has probability N^(−4) of equal
line sums. Choose a common target and the upper left two by two
entries freely. The other entries are uniquely forced with the last
two prescriptions agreeing. The binary difference space consists
of even selections of the six lines modulo complementation. Its
15 nonzero elements are nine weight-four row-column differences
and six weight-six differences between parallel lines. The latter
recover the six lines by complementation on the support.
The affine coset of a line therefore has exactly the six lines as
weight-three elements and no unit vector, also seen by taking
odd selections of lines. Three parallel lines give weight nine,
and two parallel plus one transverse give weight five.

Let G₀ count equal-sum grids. Then

    E G₀ = (k)_9/(72 N⁴),      E[G₀(G₀−1)] = O(k^(−4))

under iid sampling. For the second assertion fix a grid. The
four-row difference matrix of another grid has nine distinct
nonzero binary columns, as the even selections distinguish any
two cells and see every cell. Rank t>0 on fresh columns thus
permits at most min(9,2^t−1)<3t new labels. Each extension costs
O(1/k) in total. On the same support a different grid adds a new
projected equation by recovery of the lines. Conditional on the
first grid its projected coordinates are uniform subject to the
four constraints, by the free parameterization. This proves the
bound. For first-moment upper bounds conditional on colors simply
use projected rank four. In particular E X_s=O(1) uniformly in
the color sequence.

Given one grid, its letters are distinct with probability 1−o(1)
since no weight-two vector is in the difference space. No further
internal triple or repeat is forced at its target by the affine
coset description. Each unforced binary equality costs O(1/N).
A repeat involving outside letters can reach that target only
if its odd letter projects to the target, costing O(k/N) in all.
Distinct triples with both inside and outside letters cost
O(k²/N) by an outside unit pivot. Collisions involving outside
letters likewise have probability o(1). The remaining outside
triples add a number converging to Poisson(u), by the same private
pivot estimate as for one root. Thus the grid target has profile
6+Poisson(u) distinct rows and no repeats in the limit.

For every fixed d the fraction of all N targets having exactly
d distinct triples, no repeats and full rank tends in probability
to π_d(u), still conditional on the grid. To see this draw one
or two independent uniform targets. Outside triples there have
asymptotically independent Poisson counts by the categorical
replacement argument, conditioning on different target values.
Intersecting pairs cost O(k⁵/N²), so their supports are disjoint
with high probability. Only O(k²) rows involve the grid or are
repeats. This proves the assertion by the first and second moments.
Tightness allows evaluation at the random grid profile.

Consequently the fraction of targets partnering the grid converges
in distribution and in its first two moments to
π_{6+Z}(u), Z of law Poisson(u). Full-rank targets of that profile
all qualify, and those with deficient rank have negligible fraction.
Here boundedness allows passage to moments. Squaring and summing
over grids gives

    E X_s² / k³ → lim (k)_9 N²/(72 N⁴ k³) · E π_{6+Z}(u)² = J(u).

Indeed double counting or cross terms from multiple grids cost
O(N² E[G₀(G₀−1)])=O(k²), and the other witnesses have negligible
L² norm on this scale. Conditioning on distinctness preserves the
leading expression by the grid-conditional estimates. This
exceptional term is absent in the weak limit since X_s is nonzero
with probability O(k^(−3)).

## Combining the moments

We give the error control needed to keep the order-k³ term even
when the tie variance is larger. Let q denote the empirical vector
of color proportions, q₀ its uniform value. Conditional on colors
the expected histogram F/k is within O(1/k) in ℓ¹ of the following
smooth function of q. For each v use weight q_v and independent
Poisson means

    μ h q_v³,    μ h [ Σ_{i+j+l=3v} q_i q_j q_l − q_v³ ]

for good and mixed arrivals. Indeed compatible triples have
probability h/N conditional on the root letter. Sampling three
indices without replacement excluding the root costs O(1/k)
in the color probabilities. The private-pivot replacement error
is again O(1/k) per root, including for these conditional means.
The Poisson masses have bounded first and second derivatives in
ℓ¹ on bounded parameter sets by the forward difference identities.

It follows from the conditional histogram variance bound that
E[Y/k² | colors] and E[Q(F_v,F_w)/k² | colors] are within O(1/k)
of smooth functions of q with values C(μ) and r(μ) at q₀.
Their conditional variances are O(1/k), since the normalized
quadratics are Lipschitz on the bounded normalized histogram
domain. All statements persist on conditioning further on distinctness
by boundedness and the uniform O(1/k) collision probability.

For a single tie event of positive probability under iid colors,

    E[q−q₀ | tie] = O(1/k),      E[||q−q₀||² | tie] = O(1/k).

For h=2 the proportions on a tie are fixed. Otherwise the count
difference walk has characteristic function 1−2(1−cos t)/h.
For any fixed displacement j its length-n mass is
√h/(2√(πn)) times 1+O_h,j(1/n), by Gaussian expansion at zero
in Fourier inversion (as in #8191). This proves the tie asymptotic
and shows by fixing one or two draws that their conditional
probabilities change by O(1/k), proving both estimates. Two distinct
ties have joint probability O(1/k) by the two-dimensional Fourier
bound of #8194. On any intersection of probability O(1/k), one
also has E[||q−q₀|| times its indicator]=o(1/k) by exponential
concentration outside any fixed neighborhood. Conditioning on
distinct letters reweights color probabilities by 1+O(1/k)
uniformly, so all these bounds persist.

Set A₀=Y−k² C(μ), A₁=R−k²r(μ)T. Taylor expansion using the last
two paragraphs shows the conditional means of A₀ and of each
Q(F_v,F_w)−k²r(μ) on a single tie are O(k), and their conditional
second moments are O(k³). Hence E A₁²=O(k^(5/2)). Moreover

    E[T A₀] = o(k),      E[T A₁] = o(k).

For a single tie multiply the O(k) conditional bias by O(k^(−1/2)).
For different ties multiply the O(k²) Lipschitz coefficient by
the o(1/k) restricted deviation bound and add O(k) times their
joint probability. Also E[T |X_r−Y−R|]=O(√k) and E[T X_s]=O(1)
by the uniform conditional first-moment estimates. Finally replacing
T by T₀ in its **moments** changes its mean and variance by
O(k^(−3/2)), using the same color reweighting and boundedness of T.

Thus the cross covariance of the tie term with the rest is o(k³).
The exceptional X_s has negligible cross moment on this scale with
A₀ by uniform integrability of A₀²/k³ and the vanishing probability
of any such witness. The remaining errors have L² norm o(k^(3/2)).
These facts prove the stated moment formulas. The distributional
claim follows from the score limit since T is zero with probability
tending to one. Keeping T₀ in the variance formula covers the
tie-free odd subsequence without a special convention.

## Matching and verification

As u decreases to zero, C(u) ~ p(1−p)u²/h. Substituting the
degree-one masses into the score variance gives

    V(u) ~ σ² u³/64,
    σ² = 16 [m² + m + 12(h−1) + 12h(B−1)] / h⁸,
    m = 4(h²−1).

Indeed the two degree-one scores start at (1−p)u/h and pu/h.
Also J(u)=O(u^14). Since binom(k,4)/N=kμ/4, these coefficients
match the center, Gaussian scale and tie correction in #8194.
This is a comparison of limits, without a uniformity claim in c.

Run `sh replay.sh` here with g++ and C++17 special functions.
The replay uses undefined-behavior sanitization.

* [grid.cpp](grid.cpp) certifies the circuit lemma and checks the grid coset. Its counts
  are in [grid.txt](grid.txt).
* [kernel.cpp](kernel.cpp) checks four positive parameter values
  in six groups, including equal h with different B. It enumerates
  ordered group elements for both shared-edge coefficients, compares
  the Bessel center with the Poisson sum and checks both expected
  forward differences by a separate Newton expansion through degree
  36 at tolerance 10^(−12) times one plus the reference magnitude.
  [kernel.txt](kernel.txt) reports the two variance coefficients
  separately. These floating-point checks support the formulas.
  The limit proof does not depend on numerical fitting.
