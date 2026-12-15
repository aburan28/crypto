# A two-thirds threshold for biased Jacobi rectangles

We continue [RP #8232](https://github.com/isogeny-labs/crypto/pull/8232)
and [DD #8231](https://github.com/isogeny-labs/crypto/pull/8231).

**Result.** In the remaining balanced endpoint regime, each
of the three character coordinate systems must have a biased
rectangle with geometric mean side length at least

    p^(2/3) L^(−500),       L ≤ p^0.0000025.

The same lower bound holds for *every* rectangle reaching the
bias threshold below. The direct pairwise Jacobi sum bound
would give only about √p. We use the Gauss phases to force high
multiplicative energy, then bound that energy using positivity
and a Fourier estimate on the underlying difference map.

This excludes smaller rectangles as explanations of the
spectral obstruction. Large rectangles and vanishing of the
original endpoint statistic remain open.

## 1. Inputs and theorem

The main result is a finite-field statement. Here is its
application in the notation of RP §2. Let p be prime,
b=p^(1/4), H=√p, 0<δ<10^(−7) fixed, L=b^(100δ). In the
critical window k ≍ √p take a uniform base of k−3 letters in
Z/p and the targets. At one target use multiplicity rows of
unordered triples with repetition. Eliminate a new letter's
column with one pivot in its new rows, taking the residual
span modulo old rows, zero for old letters or no pivot.
Types are equal real spaces, with mass label count over p.
Bin type masses in (1/(2n_i),1/n_i] and take a minimizing
role as singleton, n=min n_i.

The full linear test G uses one rank-two plane and two distinct
points outside it whose secant meets it in rank one, with the
bounded one-label and environment weights of DD. Test uniform
distinct u,v and singleton u+(v−u)r with independent uniform
r off 0,1. Suppose H b^(−δ)≤n≤H b^δ and
√p ‖E[G | r]−E G‖₂≥b^(−δ). As in RP the conclusion concerns
the witnessing cell of [AR #8230](https://github.com/isogeny-labs/crypto/pull/8230)
with strip mass parameter w≥1/L and n_u≤HL after exchanging
the pair roles if necessary. It is conditional on this regime.

RP §§3–4 supply the following inputs after removing a short
mixture of rational phases. They suffice independently of
the application. Write q=p−1, Γ for the multiplicative
character group of F_p and f for a complex vector supported
off 0,1. Use counting norms and set

    h=Σ_x |f(x)|² ≤ 1,       ‖f‖∞ ≤ L^203/√p,
    T(χ,ψ)=|Σ_x f(x) χ(x) ψ(1−x)|²/q,
    E=T−(h/q) AllOnes.

We assume max T≤2L^(−200) and ‖EE*‖HS²≥L^(−24).
Attach the third coordinate γ=(χψ)^(−1). Use any two of
χ,ψ,γ as row and column, reindexing the same entries.
All statements below are for sufficiently large p.

**Rectangle theorem.** In each coordinate system there
exist nonempty X,Y ⊂ Γ with

    |Σ_{X × Y} E| ≥ η M,       η=L^(−14),    M=√(|X||Y|).       (1)

For any such rectangle in any system,

    η M ≤ |X|,|Y| ≤ M/η,       M ≥ p^(2/3) L^(−500).            (2)

A negative discrepancy even requires M≥ηq. Write
A_X(r)=Σ_{χ in X} χ(r). Each side has large Fourier mean,

    (1/q) Σ_r |A_X(r)| ≥ η L^(−406) √|X|,                     (3)

and similarly for Y. Here r ranges over F_p^*. For instance
a union of k cosets of one subgroup has Fourier mean ≤k,
so small unions relative to the right side cannot occur.

For positive discrepancy there is a subset X₀⊂X with
Σ_{ψ in Y} T(χ,ψ)≥η²/8 for each χ in X₀ and

    Σ_c |{(χ,ψ) in X₀ × Y : χ/ψ=c}|² ≫ η^19 p M.               (4)

The transpose gives the corresponding assertion on the
opposite side. The rectangles in different frames need not
be the same.

## 2. The three frames and the Sidon identity

Put weight f(x) conjugate(f(y)) at

    r=y/x,       t=(1−x)/(1−y),       x≠y,

in a q by q matrix D, zero elsewhere. These coordinates
determine x,y uniquely and range over r,t≠1 with rt≠1.
This is the Sidon property used here. The unitary character
Fourier matrix with entries conjugate(χ(r))/√q conjugates
D to E. Indeed the missing diagonal x=y would give mass h
at (1,1). Thus

    ‖E‖HS² = h²−Σ_x |f(x)|⁴,         ‖T‖HS² ≤ 2.

Every row and column of T sums to h by Parseval. Swapping
the first two coordinates corresponds to x↦1−x. Replacing
the second by γ corresponds to x↦x/(x−1), pushing f along
this permutation of the punctured field. In fact evaluating
characters χ,γ on the new argument and its complement
gives χ(−1)χ(x)ψ(1−x). The phase disappears in T. This
proves the same identities in all frames.

For simultaneous bias we need more than Hilbert–Schmidt
norm invariance. Define

    K(a,s)=f(a/s) conjugate(f((a+1)/(s+1))),    a,s≠0,−1.

This is the physical difference matrix for the second
change of frame up to row and column permutations. Indeed
for x=a/s, y=(a+1)/(s+1) the transformed coordinates
are rt=(a+1)/a and 1/t=s/(s+1). Append zero rows and columns
for the missing unit indices. The diagonal a=s contributes
zero since f(1)=0.

The *off-diagonal* squared Gram sums of D and K agree exactly.
For distinct rows a,c put r=c/a, u=(c+1)/(a+1) and
z=(s−a)/(c−a). Then

    Σ_s K(a,s) conjugate(K(c,s))
      = Σ_t D(r,t) conjugate(D(u,t)),     t=z/(z−1).

To see this, group the first arguments a/s,c/s and the
second arguments (a+1)/(s+1),(c+1)/(s+1). Both pairs have
the same second ratio t. Terms at s=a,c are zero. The omitted
s=0,−1 correspond to missing differences. The row change
is bijective onto distinct r,u≠1, as a=(1−u)/(u−r).
This proves the identity.

In any frame a row of D has squared norm ≤‖f‖∞² h. Hence
the diagonal contribution to the squared Gram sum is ≤L^406/p.
Transposition preserves the full squared Gram sum. Thus in
each frame the squared Gram sum is at least
L^(−24)−O(L^406/p). The input here follows directly from
RP §3's off-diagonal Gram bound ≥L^(−20)/2, using the same
change of variables as above. We use this stronger input
rather than only RP (7). Since ‖E‖HS≤1, every frame has
‖E‖op≥L^(−12)/2.

Take real unit singular vectors. Split into positive and
negative parts and integrate their indicator levels. For
each part the integral of the square root of level size is
O(log p), by size ≤min(q,1/t²) at height t. Thus a rectangle
attains (1), since L dominates fixed logarithms. From the
row and column sums, discrepancy of either sign is at most
min(|X|,|Y|), giving the first part of (2). Negative discrepancy
is at most M²/q, proving the stronger negative case.

For (3) bound each entry of D by L^406/p and expand the sum
of E by the Fourier identity. This gives

    η M ≤ (L^406/(p q)) Σ_r |A_X(r)| Σ_t |A_Y(t)|.

The mean on either side is at most the square root of its
cardinality by Parseval. This proves (3), including for
negative bias.

## 3. A positive rectangle forces repeated quotients

Fix a positive rectangle. Write x=|X|, y=|Y|. Put
X₀={χ in X : Σ_{ψ in Y} T(χ,ψ)≥η²/8}. Deleting the other
rows costs ≤ηM/8. Entries above 8/(ηM) cost at most ηM/4
in total by the squared Hilbert–Schmidt bound. Keep the
remaining entries in X₀ × Y as an index set Ω. They have
mass ≥ηM/2. Also M≥η L^200/2 by the entry cap and (1).

Let V have columns v_{χψ}(z)=conjugate(χ(z)ψ(1−z))/√q
on z≠0,1, indexed by Ω. Put c=V* f, extended by zero
on the rest of X₀ × Y. Then |c_{χψ}|²=T(χ,ψ) on Ω,
and Cauchy gives

    ⟨c,V*V c⟩ ≥ ‖c‖₂⁴ ≥ η² M²/4.

Here and below restrict back to Ω when applying V. Define
the normalized Gauss function on Γ by

    g(α)=p^(−1/2) Σ_{z≠0} α(z) exp(2πiz/p).

It has modulus one except at the trivial character, where
it is −1/√p. For α=χ/χ', β=ψ/ψ' the Gram entry equals

    (√p/q) g(α) g(β) conjugate(g(αβ))

when αβ is nontrivial, by the Gauss–Jacobi identity
(expand the two Gauss sums and group by the sum of the
arguments). When αβ is trivial and α nontrivial, the
actual entry has modulus 1/q by z↦z/(1−z). The model
entry has that same modulus. The remaining diagonal has
error O(1). Each row and column has at most min(x,y)
exceptions, so the error operator has norm O(1). Its
quadratic contribution is O(‖c‖₂²)=O(M), negligible by
the lower bound on M.

For each fixed χ in X₀ and ψ' in Y, the remaining inner
sum over ψ,χ' separates into two vectors and the matrix

    B_t(ψ,χ')=conjugate(g(t ψ/χ')),   t=χ/ψ',
    ψ in Y,   χ' in X₀.

Indeed the factors g(χ/χ') and g(ψ/ψ') attach respectively
to c_{χ'ψ'} and conjugate(c_{χψ}). The product of vector
norms is at most √(xy)·8/(ηM)=8/η. Thus, writing r(t)
for the quotient multiplicity in (4),

    Σ_t r(t) ‖B_t‖op ≫ η³ M² √p.                               (5)

The full matrix on Γ has norm q/√p by multiplicative
Fourier inversion of g, so every restriction has norm
≤√p. Consequently shifts with ‖B_t‖op≥c₀ η³√p carry
at least c₀ η³ M² quotient pairs for some absolute c₀>0.

### How many shifts can be large?

We claim

    Σ_t ‖B_t B_t*‖HS² ≪ p (y x² + y² x) ≪ p M³/η.              (6)

Equal rows cost at most p y x². For unequal rows their
inner product, as a function of t, is a translate of the
convolution of 1_{X₀} with

    h_λ(a)=conjugate(g(a)) g(λa),      λ≠1.

Every unnormalized Fourier coefficient of h_λ is at most
√p in modulus. Indeed summing h_λ(a) a(v) over a enforces
that the first Gauss argument is v times the second, giving

    (q/p) Σ_{z≠0} λ(z) exp(2πi(1−v)z/p).

This vanishes for v=1 and otherwise has modulus q/√p.
Counting convolution and Parseval now give ≤p x for the
sum of squares over shifts per unequal row pair. This
proves (6).

Since a large shift costs at least c₀⁴ η^12 p² in (6),
there are O(M³/(η^13 p)) such shifts. Cauchy on the
quotient pairs carried by them gives (4).

## 4. An upper bound from a positive Fourier test

Define the nonnegative weight on Γ

    W(χ)=Σ_{ψ in Y} r(χ/ψ).

Then Σ W=|X₀| y², while Σ_{χ in X₀} W(χ)=Σ r(t)².
Use the row threshold defining X₀ and positivity of T:

    (η²/8) Σ r(t)² ≤ Σ_{χ in Γ, ψ in Y} W(χ) T(χ,ψ).            (7)

The constant part on the right costs ≤x y³/q. The Fourier
sum of W is A_{X₀} |A_Y|² by convolution. Its mean absolute
value is ≤y√(xy) by Parseval and |A_Y|≤y. The same physical
bound as in (3) therefore gives

    Σ r(t)² ≪ η^(−2) [x y³/p + L^406 y M √y]
             ≪ η^(−4) [M⁴/p + L^406 M^(5/2)].                 (8)

The weight in (7) is essential. The bound on one unweighted
rectangle would not control how often the same quotient occurs.

Combine (4) and (8). If M≤p^(2/3), then M⁴/p≤M^(5/2).
Consequently

    M^(3/2) ≫ η^23 p / L^406 = p / L^728.

This proves (2), absorbing absolute constants in L^500.
For larger M the conclusion is immediate. The argument
does not show that all the required rectangles can coexist
for a genuine endpoint witness.

## 5. Checks and remaining gap

Run `sh replay.sh` with C++17 and UBSan. The [source](check.cpp)
and [output](check.txt) test the deterministic identities and
normalizations over five small prime fields. They compare the
physical and character Gram sums, check the off-diagonal
identity and Gauss transforms, and test (6) and the weight
identity on five pairs of sets per field. They do not test
the random rank estimates used upstream.

The large-shift count (6) and the positive test (8) balance
at the two-thirds scale up to losses. For denser rectangles
the constant contribution in (7) can dominate. A further
gain would follow from a stronger tail bound for the
restricted Gauss matrices or from a centered substitute
for (7) with controlled negative contributions.
