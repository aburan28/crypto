# A block design bound for affine planting

Work in Z/N for prime N with unordered triples allowing repetition.
At sum t let Δ_t be the number of multiplicity rows minus their
rational rank. We continue [the harmonic test, #8213](https://github.com/isogeny-labs/crypto/pull/8213)
(HT). Put b=N^(1/4), and take k=floor(m+xb), with m the median
first dependence at one sum and x in a fixed compact interval.
Only k ≍ √N is needed for the interaction bound.

For fixed j≥3, take a uniform (k−j)-set B, an independent uniform
target t, and an independent uniform affine image T of any prescribed
j-set. Define

    J_t(B,T) = Δ_t(B∪T) − Δ_t(B)
               − Σ_{u∈T} [Δ_t(B∪{u})−Δ_t(B)].

**Uniform interaction theorem.** For each fixed j,

    0 ≤ E J_t(B,T) ≤ C_j log(b)/b.                              (1)

This includes conditioning on B and T being disjoint. The bound is
uniform even for a different prescribed shape at every prime.

**Consequence.** For the normalized rank-gap count of HT, every
collection of o(N^((j−2)/2)/log² N) affine shapes contributes o(1)
to the degree-j variance in HT (2). At degree three this eliminates
each individual shape, including the arithmetic progression and
exceptional order-three orbits, and any o(√N/log² N) shapes together.
HT had only a conditional single-shape test at degree three.

The proof works by bounding the rank of many simultaneous relations
between subspaces. We use a matrix weight per edge so that a single
edge can carry an entire space of relations. All vector spaces below
are real. Passing from rational rows to real rows preserves rank.

## 1. A block design lemma

Let U_i be subspaces of a finite dimensional space indexed by n
vertices. Let E be a hypergraph with edges of size ≤j and pair
codegree ≤q, meaning each distinct pair belongs to at most q edges.
For W_i⊆U_i put

    r_e(W) = Σ_{i∈e} dim W_i − dim Σ_{i∈e} W_i,
    D(W) = Σ_i dim W_i,        R(W) = dim Σ_i W_i.

For L>0 choose W maximizing Σ_e r_e(W)−L D(W). A maximum exists
because the possible dimension tuples form a finite set.

**Lemma.** Any such maximizer satisfies

    R(W) ≤ 2j q D(W)/L.                                        (2)

Choose coordinates in each W_i and a basis of the relation space
ker(⊕_{i∈e} W_i → Σ_{i∈e} W_i) at each edge. Let A_e be the
matrix of these basis rows in the D(W) columns, with block A_ei
at i and zero off e. Ignore zero-size blocks. For each i and
subspace H⊆W_i of codimension d, optimality implies

    Σ_{e∋i} rank(A_ei modulo H) ≥ L d.                         (3)

Indeed replacing W_i by H loses precisely that many relations
while saving Ld in the objective. Here rank modulo H means the
dimension of the row image in W_i/H. In particular the stacked
block at i has full column rank.

For each edge take a symmetric positive definite matrix P_e≤Id of
size r_e(W). Put M_i=Σ_e A_eiᵀ P_e A_ei, which is positive definite.
Minimize

    Ψ(P) = Σ_i log det M_i − (2j/L) Σ_e log det P_e.

We include the compactness argument because individual scalar row
bounds would introduce an unwanted dependence on edge nullity.
Consider any sequence tending to the singular boundary. Pass to a
subsequence on which the orthogonal eigenbases converge on every
edge. In the limiting rotated row bases the following holds for
any nonnegative row costs c_{e,h}. A minimum-cost basis of the rows
at vertex i costs at most

    (1/L) Σ_{e∋i,h} c_{e,h}.

In fact at threshold u≥0 let H be the span of rows costing ≤u.
By (3) the number of more expensive incident rows is at least
L codim H. Greedy basis selection in increasing cost uses exactly
codim H such rows. Integrate in u. This works in the limiting
bases since edgewise rotations preserve the ranks in (3).

Apply the assertion with costs minus the logarithms of the current
eigenvalues. Every nonzero basis minor in the limiting rotations
stays bounded away from zero along the subsequence, simultaneously
by finiteness. Cauchy–Binet using the selected minor gives

    Σ_i log det M_i ≥ −(j/L) Σ_{e,h} c_{e,h} − O(1).

The constant may depend on the fixed instance and subsequence.
Thus Ψ tends to infinity there. This rules out escape of a minimizing
sequence and proves attainment.

At a minimizer vary one P_e downward by a small rank-one positive
semidefinite matrix. Differentiating log determinant gives

    Σ_i A_ei M_i^(−1) A_eiᵀ ≤ (2j/L) P_e^(−1).

Write C_ei=P_e^(1/2) A_ei M_i^(−1/2) and stack these blocks in C.
Its Gram matrix has identity diagonal blocks, and
Σ_i C_ei C_eiᵀ ≤ (2j/L) Id for each e. By the codegree bound,

    ‖CᵀC−Id‖_F²
      ≤ q Σ_e Σ_{i≠l} ‖C_eiᵀ C_el‖_F²
      ≤ q Σ_e tr[(Σ_i C_ei C_eiᵀ)²]
      ≤ (2j q/L) D(W).

Each zero eigenvalue of CᵀC costs one in this squared norm.
The row and column transformations preserve rank. All original
rows lie in the kernel of the sum map of rank R(W), so the
column nullity is at least R(W). This proves (2).

## 2. Sampling bounds for the residual spaces

Fix B,t. For a label u outside B consider only the new rows using
u and otherwise letters of B. If present, use one row to eliminate
the u coordinate in every other such row. Let U_u be the span of
the resulting rows modulo the old row span on B. Use zero if
there are no rows or if u∈B. The space is independent of the
pivot. For any added label set S write

    r_S(U) = Σ_{u∈S} dim U_u − dim Σ_{u∈S} U_u.

Each pivot contributes a separate rank unit by its private column.
The rank loss relative to separate insertions, omitting rows with
two or more different new labels, is exactly r_S(U). Each omitted
row increases defect by zero or one when restored. Thus

    r_S(U) ≤ J_t(B,S) ≤ r_S(U) + number of omitted rows.         (4)

In particular J is nonnegative. For fixed size j the expected
omitted count is O_j(k/N) by averaging t. For any W_u⊆U_u the
relation kernel for W embeds in that for U, so r_S(W)≤r_S(U).

We need quantitative continuity for successive expected insertions.
Write a_l for the mean defect increase adding a uniform fresh letter
to a uniform l-set at a fixed sum. For l comparable with k,

    0 ≤ a_{l+1}−a_l ≤ C/b.                                     (5)

The lower bound follows from (4) for two uniform fresh letters.
For the upper bound we detail the rate in HT §4. At size n let
Z_n be the mean drop on deleting a uniform member, conditional on
the sample. It has expectation a_{n−1} and bounded second moment
by the degree second moment of [DD #8209](https://github.com/isogeny-labs/crypto/pull/8209)
§1. In a nested pair of sizes n,n+1 condition the added letter
to be isolated. This tilts the smaller law by the fraction of
isolated extension choices divided by its mean and the larger
law by the isolated member fraction divided by its mean.

Both means are bounded below by a positive constant by the pair
Poisson law of [SG #8208](https://github.com/isogeny-labs/crypto/pull/8208)
§1, allowing subsequences of n/√N. Both fractions have variance
O(1/n). Changing one label changes O(n) of the N−n extension
choices by changing pair sums and repeat possibilities. Use
the transposition exposure martingale of DD §5. For the member
fraction a swap changes isolation only for the changed label and
sites on changed rows, so its expected squared change is O(1/n²)
by the same degree second moment. More explicitly, two conditional
next choices couple by transposing their labels in the completion.
If both occur the sets agree. Otherwise only the current index
changes, whose degrees in the two coupled samples have bounded
unconditional second moments. Summing over n steps proves the bound.
Cauchy–Schwarz therefore changes either expectation of Z by O(1/b)
under the tilt. On the conditioned pair Z_{n+1}=n Z_n/(n+1).
This proves (5).

For S a uniform s-set of the N labels independent of B,t, 1≤s≤b,
conditioning on the number outside B gives

    E r_S(U) ≤ E J_t(B,S) ≤ C s²/b.                             (6)

Indeed conditional on that number h the outside labels form a
uniform fresh h-set. With n=|B|, the mean joint insertion excess
is Σ_{i=0}^{h−1}(a_{n+i}−a_n) by telescoping. The conditioning
does not bias B because its size is fixed.

## 3. Integrating the design bound

Take the hypergraph of distinct affine images of the prescribed
j-set. It has at least N(N−1)/(j(j−1)) edges, since two ordered
images determine an affine map. Every pair belongs to at most
q=j(j−1) edges for the same reason. For each realization define

    Φ(L)=max_W [Σ_e r_e(W) − L D(W)].

This is the maximum of finitely many affine functions. At zero the
maximum is Σ_e r_e(U) by kernel inclusion. At qN it is zero, since
vertex degrees are at most qN. Away from finitely many breakpoints,
−Φ'(L)=D_L, the total dimension at an optimizer. Consequently

    Σ_e r_e(U) = ∫_0^(qN) D_L dL.                               (7)

All optimizers can be chosen before sampling S. For each one,
averaging r_S(W) over S gives at least (s/N)D_L−R(W). Thus (2)
and (6) imply

    (s/N − 2j q/L) E D_L ≤ C s²/b.

For L≥8j q N/b up to qN choose s=ceil(4j q N/L)≤b for large N.
Then E D_L ≤ C_j N²/(Lb). Everywhere E D_L ≤ E Σ_u dim U_u
=O(N) by the mean number of rows through a new letter, averaging
the target. Integrating both bounds in (7) gives O_j(N² log(b)/b).
Divide by the number of edges. Each affine image is equally likely.
Equation (4) with its mixed-row estimate proves (1). Conditioning
on disjointness costs a factor 1+O_j(k/N) by nonnegativity.

Using the entire integral matters. At one penalty scale the
discarded dimensions and the surviving rank would have to be
balanced against each other. Here each scale contributes at most
O_j(N²/b) per doubling of L. The logarithm comes from summing
over scales, without a cutoff on individual block dimensions.

## 4. Consequences for harmonic variance

Recall the statistic F of HT. At each sum count distinct-letter,
double and constant rows as (D,R,C). Count unordered pairs of
distinct sums with equal profiles but unequal defects, and divide
by binom(N,2)p where p is the asymptotic tie probability in HT,
of order 1/b. Let P_j be conditional averaging on including a
j-set, H_j the harmonic projection on j-sets (kernel of summation
over one-letter extensions). For a collection of affine shapes
let Ω be their union on the j-slice. Its variance contribution is

    V_j(F;Ω) = binom(k,j) binom(N−j,j)/binom(N−k,j)
                 × E_T [1_Ω(T) |H_j P_j F(T)|²],                (8)

with T uniform on all j-sets. By HT (2) the square root is a
seminorm bounded by the original slice L² norm.

Use HT §4's smooth pair average W. For clarity, keep equality of
R,C and replace the normalized D equality by a smooth bump in
(D_t−D_w)/b supported on [−η,η], normalized by p times its lattice
sum. Replace the gap test by a smooth activation of (Δ_t+Δ_w)/b
equal to zero at zero and one above η. The bump is a rescaling
of a fixed nonnegative smooth function positive at zero, and the
activation is a rescaling of a fixed smooth function in [0,1].
For 1/b≤η≤1, the proof of HT §§1,4 gives

    ‖F−W‖² ≤ C(η² + log b/b).                                  (9)

Indeed HT's short-level bound applies with h=ceil(ηb) before
smoothing ties. The binomial successive-atom estimate gives
O(η) conditional signed mean error on each disjoint tie factor.
The overlapping terms cost O(b²/N) since summands are O(b).
This justifies using the estimate also for slowly shrinking η.

Uniformly over prescribed j-sets,

    |P_j W − E W| ≤ C_j η^(−3) log(b)/b².                      (10)

To see this, draw a random affine image of the set and compare
to an independent uniform j-set, each added to B. By affine
invariance and conditioning on disjointness these give the two
means. Allowing intersections costs O_j(η^(−1) k/N) since W is
bounded by C/η and evaluated with the same normalization on smaller
sets. Use first-order Taylor expansion at B, freezing repeat marks.
Each smooth summand as a function of the scaled D difference and
defect sum has gradient O(η^(−2)) and Hessian O(η^(−3)), by the
lattice normalization. Repeat changes cost O_j(η^(−1) k/N) on
average by counting new repeats. Added row counts at a uniform
target have bounded second moments by the pair matching estimate
for each new letter and boundedly many mixed possibilities per
target. Thus remainders cost O_j(η^(−3)/b²).

Single-letter linear terms cancel between the laws by identical
one-letter marginals. Mixed D rows have expectation O_j(k/N).
The remaining defect terms are exactly insertion excesses at
the two targets, multiplied by bounded derivatives and divided
by b. Their absolute contribution is O_j(η^(−2) log(b)/b²) by (1)
and nonnegativity, also for the uniform comparison by mixing
shapes. This proves (10).

The harmonic projection has bounded sup norm at fixed j and kills
constants by HT §4. Each shape has at most N(N−1) members. Hence
for M shapes (8)–(10) give

    V_j(F;Ω) ≤ C_j [η² + log(b)/b
                     + η^(−6) M log²(b) / N^((j−2)/2)].          (11)

This proves the stated exclusion by taking η to zero sufficiently
slowly. For example for one triple shape one can take
η=(log b/b)^(1/4), giving O(√(log b/b)) variance contribution.

### What is still missing

At j=3 the centered planting table is harmonic by double
transitivity. For the full variance to vanish the root mean
square over r≠0,1 of

    P_3 F({0,1,r}) − E F

must be o(b^(−3)), by HT (7). Our smooth bound at fixed η is
O_η(log(b)/b²) in sup norm. It excludes concentration on few
shapes but leaves room for many small deviations. For instance,
an abstract centered table taking opposite values of order b^(−3)
on two comparable classes of whole affine orbits meets this sup
bound and would contribute order one in (8). Such a table need
not arise from F. What remains is to control variation across
shapes, including cancellation of the shape-independent parts
of the insertion excess and the higher Taylor terms. Even full
degree-three cancellation would leave degrees four and above in
the finite-degree criterion of HT. We claim no determinism result.

## 5. Native checks

Run `sh replay.sh` with C++17, GMP C++ headers and UBSan.
[check.cpp](check.cpp) reuses integer elimination from HT. For
N=13 and base sizes 5 through 9 it visits every disjoint base
and triple at sum zero. Translation covers all sums while preserving
affine shape. It computes full defects directly, then separately
eliminates the new columns with their actual multiplicities and
ranks the residual spaces modulo the old rows. It checks (4) in
each case, including mixed rows. [check.txt](check.txt) groups
totals by the least ratio among the six orderings. The finite
calculation tests the reduction to subspaces. It gives no asymptotic
rate. No numerical matrix scaling is used in the proof.
