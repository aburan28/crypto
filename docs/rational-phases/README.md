# Rational phases and the remaining ratio correlation

We continue [DD #8231](https://github.com/isogeny-labs/crypto/pull/8231)
and [AR #8230](https://github.com/isogeny-labs/crypto/pull/8230).

**Three results.** We classify the large kernels for two
possibly different rational phases of degree ≤N^(1/4).
The only exceptions are Jacobi products with matching
characters at 1. Even these give a power saving after the
type projections of DD. Consequently a balanced dense witness
cannot be approximated by a mixture of these rational phases
of coefficient sum ≤N^(1/32). For a general surviving witness
we prove a further inverse statement. After removing rational
correlations, many rescaled multiplicative derivatives must
still correlate in a common direction almost orthogonal to
every character in a specified coordinate.

The first result is independent of the random additive model.
The other two concern a necessary condition for survival.
The full exponent-two endpoint remains open.

## 1. Mixed rational phases

Write p=N for a large prime, e(t)=exp(2πit/p) and
I=F_p minus {0,−1}. Use counting norms unless a mean is
explicit. A rational atom is

    f(t) = χ(F(t)) e(G(t)) / √p,

where F≠0 and G are rational functions over F_p of degree
at most D, 1≤D≤p^(1/4), and χ is any multiplicative
character, including the trivial one. Degree is the maximum
of the reduced numerator and denominator degrees. Set the
atom to zero at 0,1, zeros and poles of F and poles of G.
All divisors below are geometric, over the algebraic closure.
For two atoms f,g put

    K_{f,g}(a,s) = f(a/s) conjugate(g((a+1)/(s+1))),  a,s in I.

Equivalently its operator norm bounds the four-function sum
against arbitrary unit counting-norm functions of a and s.

Call an atom **Jacobi** when G is constant and the orders of
F outside {0,1,∞} are divisible by the order of χ. Then, up
to a scalar of modulus one and O(D) deleted values, it equals

    J_{α,β}(t)=α(t)β(1−t)/√p.

Indeed factor F over F_p into monic irreducibles. Finite
fields are perfect, so the multiplicities outside 0,1 are
multiples of the character order. The characters α and β
are χ raised to the orders at 0 and 1 respectively. We
extend all characters by zero at zero.

**Kernel theorem.** Unless f and g are both Jacobi with
β_f=β_g,

    ‖K_{f,g}‖op ≪ √D p^(−1/4).                                 (1)

In the exceptional case ‖K_{f,g}‖op=1+O(√(D/p)).
No assumption that the two characters have the same order
is needed.

### Row test

Use the additive phases G,H of f,g. Write the multiplicative
parts with a common primitive character ξ, as ξ(U), ξ(V)
where U,V are powers of the two original rational functions.
Their exponents can be large. Only their divisor supports
and orders modulo p−1 matter. For each row put

    R_a(s)=G(a/s)−H((a+1)/(s+1)),
    M_a(s)=U(a/s)/V((a+1)/(s+1)).

For a,b in I call the pair exceptional exactly when

    R_a−R_b is constant and
    div(M_a/M_b) is zero modulo p−1.                            (2)

This is an exact algebraic criterion, including accidental
collisions. Equivalently the principal parts of R_a,R_b
agree at every point and the two valuation lists agree
modulo p−1. For such a pair the absolute row inner product
is (p−O(D))/p² by factorization over F_p, since only O(D)
entries were deleted. For all other pairs it is O(D/p^(3/2)).

For the latter assertion use the standard mixed Weil bound.
More explicitly, in the unnormalized sum a nonconstant
additive phase has total pole order ≤4D<p. Any pole rules
out an Artin–Schreier difference plus a constant, since the
pole order of such a difference is divisible by p. The
multiplicative character introduces only tame ramification
at O(D) points. If the additive phase is constant the second
failure in (2) gives a geometrically nontrivial Kummer
character. In either case the sum is O(D√p), uniformly in
character order. One derivation uses the rank-one
Artin–Schreier and Kummer sheaves on the projective line
with all singularities and omitted entries removed. The
tensor product is geometrically nontrivial by wild versus
tame ramification or by the Kummer test. Its compactly
supported cohomology in degrees zero and two vanishes,
and the Grothendieck–Ogg–Shafarevich formula bounds the
first dimension by the puncture count plus total Swan
conductor, O(D). The trace formula and Deligne's weight
bound give the stated estimate. The factor p^(−2) comes
from the four normalized atom values.

### Counting exceptional pairs

Suppose first G or H is nonconstant. The following alternatives
bound the number of pairs satisfying even the first condition
in (2) by O(Dp).

* A finite pole z outside {0,1} of G gives a pole at a/z.
  Its collision with a pole of the H term at (a+1)/z'−1
  is a nonidentical affine equation in a, since identical
  slopes and intercepts would require z=z'=1. Poles from
  infinity give only fixed locations 0 or −1. Apart from
  O(D) rows this pole persists away from those locations.
  For fixed such a its occurrence in R_b allows O(D) choices
  of b by the same affine formulas. A pole of H outside
  {0,1} gives the symmetric argument with the two affine
  maps exchanged. These counts hold for nonrational poles
  as well since a nontrivial affine equation over the
  closure has at most one prime-field solution.
* If either has a pole at 1, of maximum order d, the leading
  coefficient at s=a is
  c(−a)^d−c'(−a−1)^d, using zero for an absent leading term.
  This polynomial is nonzero by evaluation at 0 or −1.
  Outside O(D) rows a pole persists, forcing b=a when
  there are no other moving poles.
* With only poles at 0 and infinity left, a pole of G at
  infinity of order d gives coefficient c a^d at s=0.
  Equality forces a^d=b^d. For H use s=−1 and (a+1)^d.
* Otherwise only 0 can be a pole. For maximum order d,
  the coefficient of s^d in R_a is c/a^d−c'/(a+1)^d.
  This rational function is nonconstant by its poles and
  every fiber has at most 2d members.

When both additive phases are constant, take a valuation
of U or V nonzero modulo p−1 outside {0,1,∞}, if one exists.
The first moving-pole argument applies verbatim to this
valuation, avoiding the other factor's entire divisor support.
If none exists, both atoms are Jacobi. At s=a the valuation
is the difference of the exponents at 1. Unless β_f=β_g
it is nonzero modulo p−1 and forces b=a. If the characters
at 1 agree, the factors s−a cancel in M_a modulo powers.
All row pairs then pass (2).

For the nonexceptional kernels, the sum of squared absolute
row inner products is

    ‖K K*‖HS² ≪ Dp/p² + p² D²/p³ ≪ D²/p.

This dominates ‖K‖op⁴, proving (1). For matching β,
off a=s the undeleted kernel is a unimodular constant times

    [α_f(a) conjugate(α_g(a+1))]
    · [conjugate((α_f β)(s)) (α_g β)(s+1)] / p.

The full outer product has norm (p−2)/p. Restoring the
diagonal correction and the deleted entries changes at most
O(Dp) entries by ≤1/p, proving the exceptional assertion.

## 2. Balanced type projections

Use exactly the balanced witness of DD §1. To specify the
application, put b=p^(1/4), H₀=√p, L=b^(100δ) with fixed
0<δ<10^(−7), so L≤p^0.0000025. The environment includes a
uniform base of k−3 letters in Z/p in the critical window
k ≍ √p and the targets. At one target use multiplicity rows
of unordered triples with repetition. For each new letter
eliminate its column from the new rows by a pivot and take
the residual span modulo old rows, zero for old letters or
no pivot. Types are equal real spaces with label count over p
in bins (1/(2n_i),1/n_i]. Designate a minimizing role as
singleton, n=min n_i.

The linear test requires one rank-two plane and two distinct
rank-one points outside it whose secant meets the plane in
rank one. Include bounded real one-label and environment
weights as in DD. Test uniform distinct u,v and singleton
u+(v−u)r for independent uniform r outside 0,1. Assume

    H₀ b^(−δ) ≤ n ≤ H₀ b^δ,     √p ‖E[test | r]−E test‖₂ ≥ b^(−δ).

The assertion concerns AR's witnessing cell with strip mass
parameter w≥1/L and n_u≤H₀L after exchanging the pair roles
if necessary. There is no such restriction on n_v. For its
common ratio set C, m=|C|, let

    h(t)=(1_{1−C}(t)−m/p)/√m off 0,1, zero at 0,1.

We recall the precise DD §§1–4 inputs. In each cell environment
P,Q are the projections onto disjoint blocks of u and singleton
types respectively after level cuts, discarding blocks of
size <p^(1/4). They have ranks ≤2H₀L. In the orthonormal
additive character basis of uniform label L² put

    Y_f e_s=Σ_t f(t) e_{ts} ⊗ e_{(1−t)s} for s≠0,    Y_f e_0=0,
    A(f)²=E_cell Tr[(P ⊗ Id) Y_f Q Y_f*],

where expectation is conditional on the cell. This is a
seminorm after taking the square root. DD gives

    ‖h‖₂≤1,   ‖h‖∞≤L^50/√p,   A(h)²≥H₀/L³,
    A(f)≤√(2H₀L) ‖f‖₂,
    A(f)²≤4H₀²L² ‖f‖∞² + 2H₀L ‖K_{f,f}‖op                     (3)

for f vanishing at 0,1. The last bound separates equal
frequencies and scales each nonzero difference to 1.
For Jacobi products DD's translated-character estimate gives

    A(J_{α,β})² ≪ H₀^(3/4) L^(5/4) + L² + H₀L/p.

**Mixture exclusion.** For any family of the rational atoms
above of degree up to p^(1/4), together with all Jacobi
products of arbitrary character orders, and arbitrary
complex coefficients of sum of absolute values ≤p^(1/32),

    ‖h − Σ c_j f_j‖₂ > L^(−6).                                (4)

Indeed (1) applied on the diagonal f=g and (3) give
A(f)² ≪ L² + H₀L p^(−1/8) for non-Jacobi atoms. A Jacobi
atom differs from a scalar multiple of its product by
O(√(D/p)) in norm, so the DD estimate and continuity apply.
In either case A(f) ≪ p^(3/16) L^(5/8). The entire mixture
costs O(p^(7/32) L^(5/8)), and an error ≤L^(−6) costs
O(√(H₀L) L^(−6)). Together these are o(√(H₀/L³)).
This proves (4). The argument takes the triangle inequality
on the linear maps Y_f, so no assumption on cross terms
of different exceptional products is needed.

## 3. A derivative inverse theorem beyond rational atoms

The next conclusion holds for an arbitrary surviving h under
the same hypotheses. There is a vector f supported off 0,1
with

    ‖f‖₂≤1,    ‖f‖∞≤L^203/√p,    A(f)²≥H₀/(4L³),
    |⟨f,j⟩|≤L^(−100) for every atom j in (4).           (5)

Here the inner product uses counting measure and conjugates
the first input. Include all Jacobi products explicitly since
encoding two characters by one polynomial could exceed the
degree limit. Start at h. While an atom correlates above
the threshold, subtract the orthogonal projection onto its
span. Each step decreases squared norm by at least L^(−200).
Every atom has norm ≥1/2 for large p since it omits O(D)
entries. Thus the coefficient sum is ≤2L^200, and the
supremum estimate follows. By the atom cost just proved,
the removed part costs o(√(H₀/L³)), proving (5).

For r≠0,1 define the rescaled derivative on z≠0,1 by

    D_r(z)=p f(1/(1+(r−1)z)) conjugate(f(r/(1+(r−1)z))),

using zero for an undefined argument. In this paragraph
use the inner product p^(−1) Σ_z conjugate(u(z)) v(z),
extending by zero at 0,1. There is a unit vector V in this
norm such that

    (1/p) Σ_{r≠0,1} |⟨D_r,V⟩|² ≥ L^(−24),
    |⟨V,ψ(z/(z−1))⟩| ≤ L^(−70) for every character ψ,          (6)

where the character vectors are zero at the excluded points.
In particular at least p/L^840 ratios have
|⟨D_r,V⟩|≥L^(−13). Thus removing even the adaptive list
in (5) leaves a shared derivative pattern in a direction
with small coefficients in the indicated character system.

To prove this, put K=K_{f,f}. Equations (3),(5) imply
‖K‖op≥L^(−5) for large p, since L^408=o(H₀/L³).
For a≠b' in I make the change of variables

    r=b'/a,    t=(b'+1)/(a+1),    z=(s−a)/(b'−a).

This bijects ordered distinct rows with ordered distinct
r,t outside 0,1. The inverse has a=(1−t)/(t−r), b'=ra.
The row inner product Σ_s K(a,s) conjugate(K(b',s))
equals p^(−1) ⟨D_t,D_r⟩. The two missing s values give
undefined arguments and s=a,b' give zeros. Each squared
diagonal row norm is ≤L^812/p, hence the sum of fourth
powers of row norms is ≤L^1624/p=o(L^(−20)).
The Gram identity now gives

    (1/p²) Σ_{r≠t} |⟨D_t,D_r⟩|² ≥ (1/2)L^(−20).

The positive operator B=(1/p)Σ_r |D_r⟩⟨D_r| has trace ≤1:
the substitution x=1/(1+(r−1)z), y=rx embeds its nonzero
terms into ordered distinct x,y, giving total ≤‖f‖₂⁴.
Its squared Hilbert–Schmidt norm dominates the last display.
Take a top unit eigenvector V. Its eigenvalue is ≥L^(−24).

For W_ψ(z)=ψ(z/(z−1)), the same substitution gives

    ⟨W_ψ,D_r⟩=Σ_{x≠0} g(x) conjugate(g(rx)),
    g(x)=f(x) conjugate(ψ(1−x)).

Indeed z/(z−1)=(1−x)/(1−rx). By multiplicative Parseval
the mean over r≠0 of these squared autocorrelations (adding
r=1 by the right-hand formula) equals the sum of fourth
powers of the orthonormal multiplicative Fourier coefficients
of g. Each coefficient is ≤√(p/(p−1)) L^(−100) by (5)
applied to Jacobi products. Their squared sum is ≤1.
Thus ⟨W_ψ,B W_ψ⟩≤2L^(−200), proving the second part of (6)
by positivity and the eigenvalue bound. Finally
‖D_r‖₂≤L^406 in the normalized norm. Removing correlations
below L^(−13) in (6) gives the claimed count.

This does not exclude an arbitrary vector satisfying (5)–(6).
In particular small linear correlations alone do not bound the
derivative operator by this argument. Proving such a bound or
exhibiting a genuine obstruction remains open.

## 4. Equivalent obstruction in character coordinates

There is a useful exact form of the last operator. On pairs of
multiplicative characters form the nonnegative matrix

    T(χ,ψ) = |Σ_x f(x) χ(x) ψ(1−x)|² / (p−1).

Its row and column sums are ‖f‖₂² by Parseval, its entries
are ≤2L^(−200) by (5), yet

    ‖T − ‖f‖₂² AllOnes/(p−1)‖op ≥ L^(−12).                     (7)

Indeed on the multiplicative group squared put the weight
f(x) conjugate(f(y)) at (r,t)=(y/x,(1−x)/(1−y)), adding
coincident contributions. The diagonal x=y gives one entry
‖f‖₂² at (1,1). Off this entry r,t determine x,y uniquely
when possible. After relabeling columns by t=z/(z−1) the
off-diagonal contribution is exactly the matrix D_r(z)/p
with zero padding. Its squared operator norm is the largest
eigenvalue of B. Conjugating the full matrix by the unitary
multiplicative Fourier matrix (entries conjugate(χ(r))/√(p−1))
gives T. The isolated entry becomes the constant matrix in
(7). This identifies a necessary second singular value in
a matrix with uniformly small entries. A small maximum entry
alone does not preclude such a value for general nonnegative
matrices.

## Checks

Run `sh replay.sh` with C++17 and UBSan. See [check.cpp](check.cpp)
and [check.txt](check.txt). The tests concern the algebraic
identities and sample row counts, independently of the asymptotic
character sum and type projection estimates.

For each prime the three proportional-row counts correspond
to (G,H)=(t²,0), (1/t,1/t), and a multiplicative factor t−2
in the first atom alone. Checks also cover matched and
mismatched Jacobi products, all distinct row pairs for a
nonconstant amplitude, and character autocorrelations with
the multiplicative Parseval normalization. Small examples
test identities even outside the asymptotic degree range.
