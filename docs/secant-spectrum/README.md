# Multiplicative character test for diffuse secants

We continue [RL #8217](https://github.com/isogeny-labs/crypto/pull/8217)
using [RI #8216](https://github.com/isogeny-labs/crypto/pull/8216),
[AF #8215](https://github.com/isogeny-labs/crypto/pull/8215) and
[BD #8214](https://github.com/isogeny-labs/crypto/pull/8214).
Our target is the **linear primitive (2,1,1) term** in the shared-ratio
test. We give three restrictions on a possible obstruction.

* The list of removable directions on every vector plane can grow
  as a fixed power of N. We also remove triples with only light
  pair completions, with a threshold adapted to the number of
  distinct residual spaces.
* We express the remaining energy exactly by projected character
  sums and a Jacobi sum matrix. The three positions of the plane
  interact. Energy concentrated on o(√N) characters cannot cancel
  under this symmetrization.
* For families with few distinct plane types, translated-character
  orthogonality rules out concentration of the ordered obstruction
  on a quantitative range of small character sets.

These are unconditional reductions. We have no proof that the
remaining energy tends to zero.

## 1. Geometry and scale

Let N tend through primes and b=N^(1/4). Use the AF critical
window k=floor(m+xb) for fixed real x, where m is the lower median
of first dependence at one sum. The environment is a uniform
(k−3)-set of Z/N and two uniform distinct target sums. At each
target use the rational multiplicity rows of unordered triples
with repetition having that sum. For a new label i take only
rows introduced by i alone, eliminate its column with one pivot
and take the span modulo the base rows. Denote this real residual
space by U_i, zero for an old label or if no pivot is available.
Real and rational rank agree.

At one target let A=U_x be a vector plane, and let U_y,U_z be
one-dimensional spaces called points. Here x denotes a label
when used as a subscript or summation variable. The primitive
term is one exactly when the two points are distinct, both outside
A, and their projective secant meets A. Equivalently the points
have the same image direction modulo A. This follows by projecting
a relation to the quotient by A and excluding a relation on
the two points alone. Let P(x;y,z) denote this indicator, zero
unless dimensions are as specified.

Use labels x,x+s,x+rs for uniform x, uniform nonzero s and independent
r uniform on Ω=Z/N excluding 0,1. For a statistic G write

    D(G) = √N ‖E[G | r]−E G‖₂.

All norms over finite sets use uniform probability unless a sum
is displayed. The AF test permits deleting a term if D=o(1)
for each fixed smooth cutoff. In RL §1 the linear contribution
is P times an environment scalar plus a sum of three one-label
weights, symmetric in the positions. The scalar is bounded.
Each one-label weight is bounded by a fixed power of log N
outside a superpolynomially rare environment, with polynomial
worst-case bounds. This includes the factor 1/b in AF. Allow
summing over the two targets. Results below also apply to the
unweighted single-target indicator. They do not discard products
of P with other rank effects in the quadratic correction.

## 2. Quantitative geometric reductions

We use RI (1). A scalar product H(i,j)·f(l) on any cut of the
three roles has D bounded by an absolute constant times the
expected product of the two L² norms, using independent uniform
labels for these norms and averaging over the environment last.
With singleton categories, f is a unit category vector and H
lists allowed categories. Its squared norm averages the number
of compatible categories over pairs. We may include bounded
one-label multipliers and pay their sup norms.

### Longer lists

For each plane label choose at most b^(1/33) distinct projective
points on its plane before the affine triple is sampled. Then the
linear contribution of secants meeting the plane at a listed
point has D=o(1), even with the allowed polylogarithmic factors.
The lists may depend on the entire environment.

We supply the exponents. In RI §4's weighted collinearity proof
the expected factorization cost for one assigned direction per
label is O(b^(−1/32) polylog N) with the following cutoffs.
For completeness, bin point masses dyadically. Choose as singleton
the heaviest bin among the three roles, with masses in
(1/(2n),1/n]. Restrict the arrangement to masses ≤1/n when
measuring projective line weights. The maximum mass ρ in a
vector flat of dimension at most three has Eρ=O(b^(−1/2)) by
RI (2). For n<b^(5/16) use the point-category cost √(2n)
only when ρ≥1/(2n). Its expectation is O(n^(3/2)/√b).
Otherwise take

    τ₀=b^(1/16)/n,      τ₁=n^(−3/5).

Below τ₀ the expected squared cost is O(n τ₀ log(b)/b) by RI (3).
On dyadic bins between τ₀ and τ₁ the expected squared cost is

    O(1/(nτ) + Eρ + log(n+1)/n + n τ²)

by RI (5), at most O(b^(−1/16) polylog N). Above τ₁ the expected
cost per bin is O(1/(n² τ^(5/2)) + 1/(n τ^(3/2)) + E√ρ)
using the separate-line factorization of RI §4. The slowest term
is at most n^(−1/10)≤b^(−1/32). All bin losses are polylogarithmic.

For each list position assign that direction to plane labels and
the original point to point labels. Apply this collinearity estimate
to distinct directions. Subtract contained secants as in RL §5.
Its first squared cost there is O(b^(−3/4)) and the remaining
squared costs are O(log(b)/b) per bin. Each genuine hit selects
just one list direction. The triangle inequality over the list
now proves the assertion.

### A completion threshold

After removing lists, group plane labels by their plane and list,
point labels by their direction. The remaining event depends only
on these types. With no lists the plane type is simply A. Partition
each role by dyadic type mass (1/(2n_i),1/n_i] and write n=min n_i.
For the two point roles combine the two orders of bins, or treat
them separately with a fixed orientation and symmetrize afterwards.
All counts in this paragraph are counts of labels, including copies.

Within one bin triple consider the remaining hyperedges on labels.
The codegree of a pair is its number of completing labels. Delete
edges **all three** of whose pair codegrees in this family are at most

    q = floor(N b^(1−ε)/n),             0<ε<1 fixed.             (1)

This deletion has D=o(1) after summing bins. In particular bins
with n≤b^(1−ε) disappear entirely. Codegrees can be measured on
the unordered family, so the rule is symmetric in the point roles.

Indeed the deleted hypergraph has maximum codegree q and each edge
has residual loss ≥1. The proof of RI (3) uses only this loss and
BD's sampling bound on subspaces of the residual spaces. It applies
to the planes as well. Explicitly, maximize the sum of edge losses
minus λ times total chosen dimension d_λ. BD (2) bounds joint rank
by 6q d_λ/λ. Testing s=ceil(12qN/λ) uniform labels for
24qN/b≤λ≤qN gives E d_λ=O(qN²/(λ b)) by BD (6). Below this range
use d_λ≤2N and above it the maximum objective is zero. Integrating
gives O(qN² log(b)/b) expected deleted edges. Thus the independent
label probability is O(q log(b)/(Nb)). The event including the
codegree filter is constant on type tuples, because swapping
copies preserves the family. The types in a hit are distinct.
Use the role with parameter n as singleton. The expected squared
cost is at most 2n times this probability, hence O(b^(−ε) log b).
This proves (1)'s claim, also for the permitted one-label weights.

The same argument works on any bounded number of successive
applications of the rule. For (1) before lists the surviving
edges must have a heavy projected-point class for a plane-point
pair or a secant meeting many plane labels. A large codegree
of just one pair suffices to survive. The estimate does not
assert simultaneous high codegree on all three pairs.

## 3. Multiplicative spectrum at a prescribed plane position

Let q=N−1 from now on and let χ range over characters of the
nonzero residues. Take the plane in the first role. Let B_x(y,z)
be the symmetric real kernel given by P(x;y,z) times the desired
weight, with either both reductions of §2, one of them, or neither.
If multiple targets are used add their kernels. Its diagonal is
zero. Put

    f(r)= E_env (1/(Nq)) Σ_x Σ_{s≠0} B_x(x+s,x+rs),    r≠0.

Then f(1)=0 and f(r)=f(1/r). Define β_χ=q^(−1) Σ_{r≠0} f(r) conj χ(r).
Changing variables gives the real coefficients

    β_χ = E_env (1/(N q²)) Σ_x Σ_{s,t≠0}
                 B_x(x+s,x+t) χ(s) conj χ(t).                  (2)

For one target before deletions and without weights, retain valid
shifts s at a plane x for which U_{x+s} is a point outside A.
Partition them first by projected point modulo A, then by actual
point. Write these partitions as Π_x and Λ_x, empty for invalid x.
For a class C let v_χ(C)=Σ_{s∈C} χ(s). Formula (2) becomes

    E_env (1/(N q²)) Σ_x [Σ_{C∈Π_x}|v_χ(C)|²
                            − Σ_{C∈Λ_x}|v_χ(C)|²].            (3)

An environment or plane-label weight multiplies each bracket.
For a sum of the same weight on the two point roles, replace
each squared modulus by twice the real part of the weighted
class sum times the conjugate unweighted sum. Deletions subtract
the corresponding pair entries in (2). Alternatively, within
each projected class take its actual-point subclasses and keep
only compatible ordered subclass pairs, using the product of their
character sums. This works because at a fixed plane label the
two filters of §2 depend only on the actual point types. Formula
(3) is a difference of energies, with no sign constraint on
nonconstant coefficients.

### Omitting the identity

Write μ=q β_1/(q−1), where subscript 1 denotes the trivial character.
This is the mean on Ω. Extend f−μ from Ω by zero at the identity,
calling the result h. Its Fourier coefficients are

    c_1=0,       c_χ=β_χ+μ/q for χ≠1.

Indeed h=f−μ+μ 1_{r=1}. Thus the ordered squared D is exactly

    N q/(q−1) E,            E=Σ_{χ≠1}|c_χ|².                   (4)

The adjustment is needed for an exact finite identity. In this
application |μ|=O(polylog(N)/b) by the three-label sampling
bound BD (6), since primitive hits have loss at least one.
So its effect on the scaled coefficient norm is o(1).

## 4. Symmetrization and Jacobi interference

The sum over all three positions of the plane has conditional
mean f(r)+f(1−r)+f(1−1/r) on Ω. Relabel the ordered triple
to see this, using symmetry of the point positions. Its **exact
squared D** is

    N q/(q−1) [3E + 6 Re Σ_{χ,ψ≠1} c_χ conj(c_ψ) J_{χψ}],
    J_{χψ}=q^(−1) Σ_{r∈Ω} χ(r) conj ψ(1−r).                    (5)

In fact the three diagonal norms over the full group with
zero extension are E. All three cross inner products agree by
the six permutations of the triple and inversion invariance of h.
The displayed Jacobi matrix represents the first cross product.
Consequently the bracket times N tending to zero is necessary
and sufficient for the isolated symmetrized linear term to have
D=o(1). For the full test the remaining terms of RL §6 must be
added before squaring. This criterion does not presume orthogonality
with those terms.

For nontrivial characters |J_{χψ}|≤√N/q. To recall the proof,
when χ=ψ the substitution r/(1−r) gives magnitude 1/q. Otherwise
the product of the Gauss sums of χ and the conjugate of ψ equals
the unnormalized Jacobi sum times the Gauss sum of their product,
by grouping terms by the sum of their arguments. Each nontrivial
Gauss sum has absolute square N by expanding and summing first
over a common nonzero scale. In particular

    |cross term before the factor 6| ≤ (√N/q) ‖c‖₁².           (6)

If E>0 and ‖c‖₁²/E=o(√N), (5) is asymptotic to three times (4).
The same holds if all but o(E) of the energy lies on o(√N)
characters. Truncate to that set, use (6) there, and use the
operator norm bound one on the remainder. This bound follows
because the cross operator is the change r ↦ 1−r on Ω with
identity-coordinate deletion, between unitary Fourier bases.
Thus a nonvanishing ordered signal canceled by symmetrization
would require diffuse character energy. Equations (4) and (5)
differ in general even though each position has the same norm.

## 5. Translated-character bounds

There is an independent restriction on exceptional modes.
Suppose the plane role is restricted to at most M distinct planes
per environment and target, selected without using the tested
labels. Any subset of copies of each plane may be used. First
work before the §2 deletions. For nontrivial χ,

    |β_χ| ≤ C M/N                                             (7)

for bounded weights of the stated additive form, with the
corresponding multiplier for polylogarithmic weights. To see this,
extend χ by zero at zero. For a fixed plane the two partitions
of point labels y are fixed as x varies over its copies. For
any function a on all labels,

    Σ_x |Σ_y a(y) χ(y−x)|² = N Σ_y |a(y)|² − |Σ_y a(y)|².

Indeed distinct columns have inner product −1 by a fractional
linear substitution. Sum over the classes with a equal to the
class indicator. Their disjointness gives a bound N² per partition
even after restricting the nonnegative sum to the plane copies.
For point weights apply Cauchy–Schwarz to the two versions of
this bound. Divide by N q² and sum over planes to obtain (7).
For multiple targets sum their bounds. If a uniform restriction
on M is unavailable the calculation uses its expectation.

Thus the ordered energy on any L nonconstant modes contributes
at most O(L M²/N) to squared D, up to weight factors and o(1)
from the mean correction. In particular if L M²=o(N) for bounded
weights, these modes may be discarded. Polynomial slack permits
polylogarithmic weights. This conclusion on the scaled norm
persists after the §2 deletions by orthogonal projection of the
discarded ordered functions, which have D=o(1). The pointwise
bound (7) itself need not persist for arbitrary center-dependent
lists.

A second version replaces M by the number of distinct **classes**
needed to realize the two partitions across the selected planes.
For every distinct label subset C used as a class, sum its
squared character sums over the union of centers using it. It
occurs at most once per center in each partition. The same
identity gives the sharper replacement

    M_eff = (Σ_{distinct C in Π} |C| + Σ_{distinct C in Λ} |C|)/N,

where the classes are expressed in absolute label coordinates,
before translating by the center. One can average M_eff over
environments. This bound takes advantage of coincident projected
classes without requiring coincident planes.

## 6. Scope and checks

With no restriction on M_eff the last estimate can be too weak
even for a single mode. The sampling estimate controls total hit
probability, while (5) needs centered RMS o(N^(−1/2)). We have
not proved that bound for the diffuse configurations surviving
§2, or ruled out cancellation between their symmetrized signal
and the remaining primitive and quadratic terms. This leaves
the third Johnson component open.

Run `sh replay.sh` with C++17 and UBSan. [check.cpp](check.cpp)
constructs labeled residual examples from binary four-vectors
at four primes. Integer elimination tests secants directly and
checks the projected versus original collision identity for every
valid shift pair. The code independently sums characters by
classes and compares the adjusted coefficients to the direct
transform, checks the Jacobi bound, and verifies both energy
identities to absolute tolerance 10^(−12) using long double.
[check.txt](check.txt) reports the ordered and symmetrized
mean squares with denominator q before multiplication by Nq/(q−1).
The listed column counts hits through the first plane generator.
These finite examples are not random fiber estimates.
