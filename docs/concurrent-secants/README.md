# Removing a pair-selected direction from a secant test

We continue [RW #8219](https://github.com/isogeny-labs/crypto/pull/8219),
using [RL #8217](https://github.com/isogeny-labs/crypto/pull/8217),
[RI #8216](https://github.com/isogeny-labs/crypto/pull/8216),
[SS #8218](https://github.com/isogeny-labs/crypto/pull/8218)
and [BD #8214](https://github.com/isogeny-labs/crypto/pull/8214).
We study the linear primitive (2,1,1) contribution to the
third Johnson component of the critical triple-profile rank gap.

**Result.** Through type scales n≤b^(3−ε), for each fixed ε>0,
the contribution reduces to a filtered large-class term. Through
n≤b^(4−ε), any additional small-class term reduces to witnesses
lying in a single four-dimensional vector subspace selected by
the endpoint pair. There the remaining meetings are diffuse and
two random remaining planes are typically skew. Here b=N^(1/4),
and the precise bin and error conventions are below.

The subtraction changes the large-class term. We do not prove that
the original small-class indicator alone has negligible norm.
A single meeting point can be shared by planes from both classes.
Taking the small-class filter inside the Fourier factorization
would incorrectly make a pair-selected test depend on all three
labels.

## 1. Model, bins and estimates

Let N tend through primes. Take a uniform base of k−3 labels in
Z/N, k ≍ √N as in RW. At a target sum take the multiplicity rows
of all unordered triples with repetition. For a new label, eliminate
its column from the rows introduced by it alone using one pivot.
The remaining row span modulo the old rows is its residual space,
zero for an old label or no pivot. Real rank agrees with rational
rank here. The base and targets form the environment.

At one target call a two-dimensional vector space A a plane and
one-dimensional spaces y,z points. A hit has y,z distinct outside
A and their secant span(y,z) meeting A at one point. Equivalently
the two points have the same image direction modulo A. In projective
terminology A is a line. We use vector dimensions throughout.

The three tested labels are u,v uniform distinct and (1−r)u+rv
with r uniform outside 0,1. Use the seminorm

    D(G)=√N ‖E[G | r]−E G‖₂.

We may discard a term with D=o(1). Bounds hold with environment
and one-label multipliers growing as any fixed power of log N,
as in SS §1. This includes the linear coefficients, and permits
summing over both targets and all choices of the plane role.
We make no assertion for arbitrary multipliers on whole triples.

A type is a residual space, with mass the number of labels carrying
it divided by N. Bin the three type masses in (1/(2n_i),1/n_i]
for powers of two n_i, and put n=min n_i. Work one bin triple
at a time. Use all types of mass ≤1/n as auxiliary pool, including
those outside the tested bins. For each plane, partition outside
pool points by projected direction modulo that plane. The mass α
of a class counts all its copies in the pool. A hit belongs to
one such class. All masses use denominator N per sampled label.
In counting arguments the labels are independent, so copies count.

We use three estimates.

1. By RI §2 a product H(y,z)·f(A) of vectors has D at most a
   constant times the expected product of their L² norms over
   independent arguments. Any singleton role works. For an event
   determined by types in a bin, of conditional independent mass p,
   the cost is O(E√(np)) by RW (1). Use the heaviest bin as
   singleton. A pair lists compatible singleton types, each of
   mass >1/(2n). The same bound holds for a bounded table supported
   on the event, taking its values as coordinates.
2. A nonnegative measure on ordered dependent triples of distinct
   labels with each pair marginal bounded by q/N² at every pair
   has expected total mass O(q log(b)/b) by RW (2). We use only
   spaces of dimension at most two. The parameter q may be any
   positive deterministic real number.
3. On a uniform l-set of labels, l≤b, the expected rank loss
   (sum of individual dimensions minus dimension of the sum)
   is O(l²/b) by BD (6). This upper bound holds for any subspaces
   selected before the draw by inclusion of relation kernels.

All discarded costs below save powers of b. Polylogarithmic
weights and the sum over O(log³ N) bin triples are harmless.

## 2. Parameters and a trimming lemma

Fix 0<δ<1/100, as small as necessary. Set

    h=b^δ/n,    τ=b^(1−8δ)/n,    s=τ²/h=b^(2−17δ)/n,
    γ=b^(−5δ),   κ=b^(−2δ),     ρ=b^(−1+3δ).

Small means α<h. The coarse range is n≤b^(3−22δ).
The extended range is n≤b^(4−80δ). Taking δ<ε/80 suffices
for the two assertions in the introduction. Bins with
n≤b^(3/2−δ) can already be discarded by RW §2.

**Trimming lemma.** In a given pool of nonzero spaces, greedily
remove the labels meeting any vector flat of dimension ≤4 in a
nonzero vector whenever their remaining mass is ≥a. Stop when
there is no such flat. For a≥16/b the expected removed mass
is O(1/(ab)).

Indeed for removed mass M the number of chosen flats is ≤M/a.
Choose one direction per removed label in its removing flat,
and zero for the others. Their total span has dimension ≤4M/a.
In a uniform l-set the conditional expected loss is at least
l M−4M/a. Use l=ceil(8/a) and estimate 3. The case a>1 is
empty. Only finitely many label subsets can be removed, so one
can break ties deterministically and always remove whole types.

Trim the plane pool with a=ρ. In the coarse range also trim the
point pool with a=s/2. Use only untrimmed tested roles in the
small term. For a removed role of mass M the small hit mass
is ≤Mh, by fixing that role and summing over the plane or first
point, then bounding the last point by its class mass. Thus
the squared cost is O(nh E M), which is O(b^(−2δ)) for planes
and O(n b^(−3+18δ)) for points in the coarse range. Throughout
the proof α and the definition of small use the original pool.
We have not trimmed the original large term.

## 3. The remaining small witnesses

For an ordered pair y,z of untrimmed pool points let W(y,z)
consist of all untrimmed pool plane labels giving a small hit.
Put β=|W|/N. If β<τ the corresponding hit measure is removable
by estimate 2, since its other two completion masses are at most
h<τ. The squared cost is O(nτ log(b)/b). Also

    E_{y,z} β ≤ h,       Pr_{y,z}(β≥τ) ≤ h/τ                    (1)

in each environment, counting invalid pairs as zero.

For β≥τ choose A,B independently from W. Call a pair separate
if its meeting points on the secant differ. They then span the
secant and y,z lie in A+B. We repeat the transfer of RW §4 in
a form that needs no binning of β. For fixed A,B put

    λ(A,B)=E_{y,z} [1{β≥τ, A,B∈W, separate}/β],

with the integrand zero off the event. Weight the ambient point
pair measure by β, draw A,B as above and keep separate pairs
with λ<τ. Push to (A,B,y). This triple is dependent. The A,B
marginal is at most τ/N² by construction. Either plane-point
marginal costs at most h/N² because summing out the other plane
cancels the witness normalization. Estimate 2 and Markov thus
allow discarding entire endpoint pairs whose conditional chance
of such a draw exceeds γ. The squared cost is
O(n τ log(b)/(γ b))=O(b^(−3δ) log b). Call the remaining
pairs with β≥τ eligible.

If λ≥τ, the mass of shared ordered endpoint pairs with separate
meetings is ≥τ². Their first endpoints alone have mass ≥s
since for each the second endpoint costs at most h. In the
coarse range this is impossible by point trimming inside A+B.
Hence for eligible pairs in that range the chance of separate
meetings is ≤γ.

In the extended range λ≥τ requires A,B skew, meaning A∩B=0.
Indeed if dim(A+B)=3, all shared first endpoints outside A
would belong to one projected class of mass <h, whereas s>h.
Equal planes cannot give different meetings. In the quotient
by A, the four-flat A+B now determines a projective line
carrying mass ≥s of small projected classes at A. The same
holds with A and B interchanged.

## 4. Subtracting the meeting points on all classes

For each eligible pair take the distribution of its meeting
point under W. Select every point of probability at least γ.
This set depends only on y,z and the environment. It has at
most 1/γ elements, all on the secant and different from y,z.
Each selected point has mass ≥γτ of untrimmed plane labels
through it. On ineligible pairs the list is empty.

Subtract the indicator of a hit through a selected point, for
**all** untrimmed roles in the tested bins. We show that this
subtraction costs o(1) in D even in the extended range.

First count incidences of the selected points with the tested
plane A. Use the list indicator vector for the pair and the
indicator of all points on A with untrimmed plane mass ≥γτ
for the singleton. The pair squared norm is at most h/(τγ)
by (1). For the other factor we need the weighted rich-point
estimate of RL §2. At threshold u≥γτ its count is at most

    C [1/(√n u²) + (ρ+log(n+1)/n)/(n u³) + 1/u].

Indeed the plane labels represent projective lines of individual
mass ≤1/n and at most ρ mass coplanar after trimming. A generic
projection to projective three-space preserves these incidences
and every coplanar subfamily, and nγτ=b^(1−13δ) tends to infinity.
Multiply the count by 2u on each dyadic mass bin and sum. The
squared cost of the incidence representation is at most

    O(log N) · h/(τγ) ·
       [1 + 1/(√n γτ) + (ρ+log(n+1)/n)/(n γ²τ²)].

The prefactor apart from logs is b^(−1+14δ). The second term
in brackets is √n b^(−1+13δ) and the ρ term is n b^(−3+29δ).
Thus even at n=b^(4−80δ) all terms save a power.

**Contained secants.** If A equals span(y,z), the incidence
count adds the list length instead of zero. In every other case
it counts the desired indicator exactly, since two different
projective lines meet in at most one point. The contained
correction is therefore a bounded pair table times the indicator
A=span(y,z), with multiplier at most 1/γ. Here are details
checking both Fourier cuts for this multiplier.

Use the heavier of the two point bins, say y, with parameter
p=min(n_y,n_z). Measure the mass of points in A using all point
types of mass ≤1/p. If that mass is ≤b^(1/4)/p, the pair A,z
must be incident and lists at most 2b^(1/4) eligible y types.
Each coordinate can store the multiplier evaluated at the listed
y type and z. The pair incidence probability is O(1/b) in
expectation by estimate 3 with l=2, allowing diagonal error 1/N.
The expected squared cost is O(γ^(−2) b^(−3/4)).

Otherwise bin this mass in [u,2u). The probability that y,z
determine a line in the bin is O(log b/b) in expectation.
Indeed attach a third distinct direction on the line, available
mass ≥u−2/p≥u/2. The dependent triples have completion masses
≤2u at each pair, so estimate 2 applies. Use A as singleton
category and y,z to prescribe that category, storing the
multiplier directly on the pair. This costs O(γ^(−2) log(b)/b)
in expected square per bin. Thus the correction is negligible.
All filters read by the listed coordinates depend on types,
including tie-breaking in trimming.

For clarity, let L be the large hit indicator and S the small
one on untrimmed roles. Let J indicate a selected meeting on
untrimmed roles. The identity used here is

    L + S = J + (L − J L) + (S − J S).

On trimmed roles retain the original large hits and discard
the small ones as above. The proof bounds J itself. It makes
no separate small-norm claim for J S. In particular eligible
pairs may have other large hits that are unaffected.

## 5. The two ranges

**Coarse range.** If meeting probabilities are p_i, then
1−Σ p_i²≤γ by §3. Since Σ p_i²≤max p_i, unselected points
carry mass at most γ. The squared cost of residual small hits
on eligible pairs is O(nhγ)=O(b^(−4δ)) by estimate 1. This
leaves only the filtered large term, as claimed. One may also
apply RW §3's large-class restriction with threshold τ here,
requiring at least 1/3−b^(−δ/4) of point pairs inside the class
to be distinct with plane completion mass ≥τ. Its discarded
mass bound gives squared cost O(n τ b^(3δ/4) log(b)/b).
This step remains valid after the pair-selected subtraction
since the mass estimate applies to the whole failed family
and the remaining bin table is type-dependent.

**Extended range.** We show that a new four-flat can be selected
by the point pair alone. For each plane A form the weighted
points in the quotient by A from the small projected classes,
using only untrimmed point labels. Each weight is <h. Call a
projective line there rich if it carries mass ≥s. The number of
rich lines is O(1/s) uniformly in the extended range. Indeed
s/h=b^(2−18δ), so RI (5) applies with a dyadic parameter
comparable to 1/h (rounded down). It gives the bound

    O(h²/s⁴ + h/s³ + 1/s) = O(1/s),

since h/s²=n b^(−4+35δ)=o(1) and h≤s. The estimate uses only
the real weighted point configuration and the trivial bound one
on coplanar mass. If s>1 there are no rich lines.

Call a projected class ambiguous if it belongs to two or more
rich lines. Distinct lines meet at most once, so ambiguous
classes have total mass O(h/s²) at each A. The small-hit mass
with ambiguous class is O(h²/s²). Discard endpoint pairs on
which a random W witness is ambiguous with probability >γ.
The squared cost is

    O(n h²/(γ s²)) = O(n b^(−4+41δ)).

Again this is negligible throughout the extended range.

For each surviving pair let r₀ be the fraction of W not selected
by §4, meaning its meeting point is off the list. Discard the
remaining small hits if r₀<κ. This costs O(nhκ)=O(b^(−δ))
in squared norm. Otherwise condition two independent witnesses
on both being unselected. Their chance of the same meeting is
at most γ/κ since each remaining atom was below γ. Their chance
of a separate meeting with λ<τ is at most γ/κ². Either witness
is ambiguous with probability at most 2γ/κ by the union bound.

Outside these exceptions the two planes are skew by §3 and
their sum is a four-flat. At each plane its quotient line is
the unique rich line through the tested projected class. Thus
each individual witness can name the same four-flat from its
own plane and the endpoint pair. Take the preimage of that
unique line, or declare failure if it is not unique. Two
independent names agree at a valid flat with probability
1−O(γ/κ²). The largest valid atom has at least this mass
by the sum-of-squares bound. Choose that flat H(y,z), breaking
ties deterministically. The lost small hits from requiring
that name have squared cost O(nhγ/κ²)=O(1) with the crude
bound. To get a power saving, weight the error by the original
unselected mass r₀. More precisely the three error bounds before
replacing r₀ by κ are γ/r₀, γ/r₀² and 2γ/r₀. Multiplying by r₀
gives total lost fraction O(γ/κ) of W. The squared cost is
therefore O(nhγ/κ)=O(b^(−2δ)).

Consequently the surviving small term can require A⊂H(y,z),
with the specified name, and y,z⊂H(y,z). Among unselected pool
witnesses, two independent draws are skew with probability
1−O(b^(−δ)) and each meeting atom has probability at most
b^(−3δ). These statements are conditional on the endpoint pair
in the pool. They do not assert the same bounds after conditioning
on an arbitrarily narrow plane bin.

## 6. Limits and finite checks

The output of the reduction is a modified linear test. It retains
the large term with selected meetings removed on untrimmed roles,
the four-flat term where applicable, and the original test at
finer scales beyond the extended range. Choose the same filters
on exchanging the two point positions to preserve symmetry.
The remaining four-flat is allowed to vary with the pair. No
bound here forces the centered affine average of that test or
the large-class term to vanish. Products of primitive effects
in AF's quadratic correction also remain open.

Run `sh replay.sh` with C++17 and UBSan. [check.cpp](check.cpp)
uses the exact integer geometry of RW on 15 nonzero binary
four-vectors and 55 spanned planes. It sweeps class cutoffs and
point pairs, selects a largest meeting atom, verifies the
incidence subtraction including the contained case, and checks
the minority bound by counting ordered separate meetings.
[check.txt](check.txt) includes 420 selected hits in large classes,
illustrating why retaining the original large term unchanged
would break the identity. The finite sweep tests the single-point
version of the subtraction and does not estimate the asymptotic
incidence constants.
