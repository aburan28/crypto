# A common set of ratios at the exponent-two boundary

Continuing [DS #8228](https://github.com/isogeny-labs/crypto/pull/8228),
with [SS #8225](https://github.com/isogeny-labs/crypto/pull/8225),
[LS #8224](https://github.com/isogeny-labs/crypto/pull/8224)
and [RW #8219](https://github.com/isogeny-labs/crypto/pull/8219).

DS proves vanishing below limiting exponent two. Here we give
a necessary condition for a signal at that boundary, including
a small power interval above it. A **single** set of ratios C
must have large intersection discrepancies with many disjoint
type sets under many affine maps. The maps have to be supported
by the signed geometric test. Their abundance nearly saturates
the elementary second moment bound in the sense quantified below.

## 1. Setting and statement

Use DS §1. N is prime, b=N^(1/4). The environment includes a
uniform base of k−3 letters in Z/N, k ≍ √N in the critical
window, and the targets. At one target use multiplicity rows
of unordered triples with repetition. At each new label use
one pivot to eliminate its column from its new rows and take
the residual span modulo old rows, zero for old letters or no
pivot. Equal real spaces form types with mass equal to label
count over N. Fix bins of masses (1/(2n_i),1/n_i] and designate
one role attaining n=min n_i as heaviest.

A hit consists of a rank-two A and distinct rank-one y,z outside
A with span(y,z) meeting A in rank one. Order the roles so
the heaviest is last. The tested labels are u,v uniform distinct
and g(r)=u+(v−u)r for r independent uniform off 0,1. Permuting
the original roles permutes ratios bijectively. Put

    D(G)=√N ‖E[G | r]−E G‖₂.

Take G to be the hit indicator on these bins times a product
of three real one-label weights and an environment factor
bounded by one in absolute value. Fixed polylogarithmic
bounds may first be divided out. The conclusion applies to a
contributing summand of a polylogarithmic sum with the
corresponding loss in the hypothesis. We isolate one target,
bin triple and ordering.

**Inverse theorem.** Fix 0<δ<1/10000. For all sufficiently
large N, suppose

    b^(2−δ) ≤ n ≤ b^(2+δ),       D(G) ≥ b^(−δ).

There exist C ⊂ Z/N of size m≥b^(2−22δ), a dyadic scale
1≤B≤b^(1−4δ), and numbers π,w in (0,1] satisfying

    π ≥ b^(−3/4−5δ),
    b^(−8δ) √(B/(πb)) ≤ w ≤ b^(4δ) √(B/(πb)).                 (1)

On an event of probability ≥π b^(−20δ), there are at least
n w b^(−20δ) **distinct heaviest types** from the same strip
of budget B in §3. Each has a subset S of its labels with

    (N/n) b^(−20δ) ≤ |S| ≤ N/n.

The sets S are disjoint in each environment. With unit weights
they can be the entire types. For each S at least

    N(N−1) b^(−20δ) / (n (πw)²)                               (2)

distinct affine bijections g satisfy

    | |g(C) ∩ S| − m |S|/N | ≥ b^(−11δ) π w √m.               (3)

For each map the two labels g(0),g(1) and this type must be
on the support of the terminal residual defined below.
The maps may vary with S. The set C is common even across
environments. It may include 0 or 1.

In particular πw≥b^(−7/8−11δ), so (3) is at least
b^(1/8−33δ) in absolute count and at least b^(1/8−23δ)
times the uniform affine standard deviation when positive.
For a fixed S the fraction satisfying (3) is at most
b^(22δ)/(n(πw)²) by (4) below. The gap from (2) is a factor
b^(42δ). Thus even if single exceptional maps are easy to
construct, an explanation by very few such maps per type
cannot suffice at these thresholds.

## 2. Two elementary bounds

Write E_g for uniform averaging over the N(N−1) affine bijections.
For any real f on Z/N and coefficients h of sum zero, double
transitivity gives

    E_g |Σ_r h(r) f(g(r))|²
      = N/(N−1) Var(f) Σ_r h(r)².

For X(C,S)=(|g(C)∩S|−m|S|/N)/√m this implies

    E_g X(C,S)² = (N−m)/(N−1) · (|S|/N)(1−|S|/N).             (4)

This uses sampling without replacement. Substitution in
Chebyshev gives the stated comparison.

We also need a deterministic bound for extremely rare
environments. As in LS §2 represent dependence Z by vanishing
of the trilinear exterior product after generic projection
to vector dimension four, using plane wedges and point
representatives. It includes the pair defects. For every
fixed environment and any restriction of the roles to type
subsets of their bins,

    D_frozen(weighted Z) ≪ n^(3/8).                            (5)

Here only the ratio and affine map are random. To see this
use SS §§2–4 with the following deterministic estimates.
At dyadic budget R greedily extract R groups of zeros of
nontrivial actual queries per role and subdivide as in SS §3.
The point groups have rank ≤3. The plane wedge groups lie
in a hyperplane and on the Plücker quadratic. By the SS
index bound the counts are O(R³) and O(R⁴), respectively.
These counts and nesting use no random sampling. The maximum
nontrivial remaining query mass is ≤1/R by greed. The
partial zeros inside groups also cost O(1/R) by the node
threshold sum, since total mass is ≤1. The signed residual
of SS §2 therefore has support mass O(1/R) by its fiber
lemma. The change on refining one role reads only the new
category there. The frozen category estimate costs O(√(Kp))
for K categories and support mass p by the Hilbert bound
in SS §1. Each change thus costs O(R^(3/2)). Start with the
bounded cost at 1, stop at R comparable to n^(1/4), and pay
O(√(n/R)) for the final residual by the ≤2n heaviest types.
This proves (5) including all bounded one-label weights.

## 3. Isolating a strip without losing rare events

In the rest of the proof ≲ suppresses fixed powers of log N.
The union of pair defects has D≲b^(−3/8) by the estimates in
LS §2. It suffices to work on weighted Z.

Run DS with T the largest power of two ≤b^(1−4δ). This
shorter run still has T≤n/b. On the heaviest role extract
T greedy groups meeting rank-four flats. Use the first group
(B=1), the strips of groups B+1 through 2B for dyadic B<T,
and the remainder (B=T). In each strip run the other-role
refinements through B. Use DS §3's assigned spans and let

    L = Σ_J (−1)^|J| U_J,

where U_J tests identical vanishing over the assigned spans
in roles J, fixing the other inputs. In particular U_empty=Z.
L is a bounded type table supported on Z. At terminal budget
B write p_e for its independent-label support mass in
environment e and w_e for the strip mass. The other roles
are still in their specified bins. The argument of DS §6
up to the terminal step gives

    D(weighted (Z_strip−L)) ≲ (B/b)^(3/4)+b^(−1/4)+√(n/N).

This holds also after multiplication by any environment
indicator, since the increment estimates bound expected
frozen norms. The increment argument uses only B≤T≤n/b
and B≤b. It does not require T comparable to n/b. Summing
over strips gives o(b^(−2δ)). Thus some strip has weighted
L with D≥b^(−2δ).

Bin positive w_e,p_e dyadically with upper endpoints w,p
and lower endpoints w/2,p/2. Zero values contribute nothing.
There are O(log² N) cells since positive masses are ≥N^(−3).
By the triangle inequality one cell E of probability π has

    D(1_E · weighted L) ≥ b^(−3δ).                              (6)

In fact we can choose the strip and cell with D at least
c b^(−δ)/(log N)^3 by summing over all strip-cell choices.
The increment estimate with E imposed is o(b^(−2δ)). Thus
(5) applied to Z on this strip implies C π n^(3/8) ≥ b^(−2δ)
for large N. This gives the lower bound on π in (1).

### Conditional mass bounds

The DS estimates imply on this cell

    w ≲ π^(−1/2) √(B/T),
    p ≲ π^(−3/2) b^(−3/2) B^(−1/2).                            (7)

Here are the details since a first moment on p alone does
not follow from the usual norm estimate. The first inequality
is DS (2) and Cauchy on E. For the second use DS §§4–5.
Up to absolute constants the support is bounded by the sum
of the following nonnegative masses:

* aρW from participating line sections,
* √B W/n from concentrated pencils,
* a remaining mass p₀ with E[p₀/q]≲1/b,
* ρ/n and 3/N from equal points and repeated labels.

The heaviest flat cap a and fiber scale q have L² norm
≲1/√(Bb). The maximum rank-four mass ρ and the greedy
envelope W have L² norm ≲1/√b. On a subset of E of measure
at least π/2 all four variables and p₀/q are simultaneously
at most a fixed large constant times their respective norm
bounds times π^(−1/2) for L² or π^(−1) for L¹, by Markov.
Substitution gives (7), using Bb≤n. The lower bound p_e>p/2
throughout the cell is essential here.

The category bound on the cell gives

    b^(−3δ) ≲ π√(n w p) ≤ b^(2δ)                               (8)

for large N, where the upper bound follows from (7) and
T comparable to b^(1−4δ). Solving the lower bound with
the upper estimate for p yields the lower bound on w in (1).
The upper estimate in (7) gives the other side of (1).

## 4. A common contrast across environments

Let F(r) be the conditional expectation in (6), with the
event indicator included. Take the real contrast h equal to
(F minus its mean) divided by the counting ℓ² norm of that
difference on the allowed ratios. Extend by zero at 0,1.
Then Σh=0, Σh²=1 and

    Σ_r h(r) F(r) ≥ (1/2)b^(−3δ),      ‖h‖∞ ≤ b^(−1+4δ).        (9)

Indeed for each fixed allowed ratio the affine labels have
uniform ordered distinct pairs. For each environment give
the dependent triples of distinct labels their affine
probability mass. Pair marginals are ≤1/(N(N−1)), so RW (2)
bounds the expected mass by O(log(b)/b) uniformly in r.
The table L is bounded and supported on dependence. This
proves the sup bound after normalization. Values of F at
the two excluded ratios are immaterial.

Index the heaviest types in each strip by i and let f_i
be the singleton weight on the labels of type i and zero
elsewhere. Let G_i be the set of maps whose first two labels
give nonzero L with that type. Its definition includes the
bin tests. Write ν for expectation over environments with
1_E included, followed by summation over i and uniform map
average. On this space put G=1_{g in G_i}. We have

    ∫ G dν ≤ 2N/(N−1) · π n p,     Σ_i E_label f_i² ≤ w.

The first inequality uses type masses >1/(2n) and changes
independent pairs to distinct ones. Thus for any sum-zero
contrast k,

    ∫ G |Σ_r k(r) f_i(g(r))| dν ≪ π√(n p w) ‖k‖₂              (10)

by double transitivity and Cauchy. On h the left side is
at least c b^(−3δ) by (9), since the remaining factors,
including L and the two other label weights, are bounded.

Represent h by integrating indicators of its positive and
negative level sets from zero to ‖h‖∞, subtracting the
constant m/N for a set of size m. This identity holds since
h has sum zero. Levels of size <b^(2−22δ) cost in total
O(b^(−1+4δ) b^(1−11δ) b^(2δ)) by (8)–(10), negligible.
For each sign the integral of √m over levels is O(log N)
by m(t)≤min(N,1/t²). Hence one common level set C of size
m≥b^(2−22δ) satisfies

    ∫ G | |g(C)∩S_i| − m|S_i|/N | /√m dν ≥ b^(−4δ),            (11)

for suitable S_i. To obtain S_i, integrate the positive and
negative level indicators of f_i on its own type over [0,1],
using triangle inequality and choosing one sign and level
for the whole space. With unit weights use the types directly.
C is chosen before looking for individual exceptional maps.

## 5. How many types and maps

In (11) the contribution below the threshold |X|≥b^(−11δ)πw
is O(b^(−11δ) π² n w p)=O(b^(−7δ)). For the remaining
contributions use (4) and Cauchy. Each of the following
deletions costs O(b^(−10δ) π√(n p w)) or O(b^(−10δ)).

1. Types with |S_i|<(N/n)b^(−20δ) have total variance per
   environment at most 2w b^(−20δ), since there are ≤2nw types.
2. For types failing the map count (2), the selected map
   mass summed over types is at most
   2nw b^(−20δ)/(n(πw)²) per environment. Total variance
   is ≤w there. Apply Cauchy and multiply by π.
3. Environments with fewer than nw b^(−20δ) remaining types
   have total remaining variance ≤w b^(−20δ) each.
4. If the surviving environments had probability <π b^(−20δ),
   their total contribution would also be negligible by (10)
   with the level indicators, restricting both factors to
   that probability and using the uniform cell bounds.

All losses are o(b^(−4δ)) by (8), proving the theorem.

The argument leaves open whether this many disjoint sets can
have the required discrepancies for the same C on geometrically
allowed pairs. Double transitivity by itself gives only (4).
The result is an inverse statement, with no assertion that the
endpoint contribution is nonzero or that it vanishes.

## Checks

Run `sh replay.sh` with C++17 and UBSan. The [source](check.cpp)
and [output](check.txt) check finite identities in the affine
part. They do not test the asymptotic sampling estimates.
