# Inert products and single primes have the same distribution of pairing tables

**Paper argument for review.** The [Lean file](Cube.lean) checks the
finite identities specified below. The arithmetic and asymptotic claims
remain unverified in Lean. The rank consequences are upper bounds. No
distributional equality of Mordell–Weil ranks is asserted.

Let E/Q have no rational two-torsion. Let Σ contain infinity, 2 and
every bad prime, and be finite. Let **I** consist of the primes outside
Σ inert in the cubic root field. Let **D** consist of all positive
squarefree products of primes in I, including 1. No individual
local-square restriction is imposed.

For d in D record its square classes at Σ, the subgroup Sel₂(Eᵈ/Q)
of H¹(Q,E[2]) and its full Cassels–Tate pairing, using the canonical
identification on two-torsion. Call this tuple the table of d.

**Proposed result.** Every table in D is realized by a positive relative
density of primes in I. The limiting table distribution on D ordered by
d is exactly the one on I ordered by prime size. This holds also after
conditioning on any occurring local profile at Σ. In particular even
the table of the original curve occurs with positive relative density.
Our conductor-389 example below gives an explicit multiplicative test
and a rank-zero subfamily of order X/(log X)^(2/3).

## 1. One finite list of cochains

Write V = E[2] and B for the binary Weil pairing. Let λ(d) be the
tuple of local square classes of d at Σ in additive notation. Two d
with the same λ have the same Sel₂ subgroup Wλ. Indeed the twists
are locally isomorphic at Σ. At any dividing prime the full H¹ of V
vanishes because the algebra is unramified cubic and norm on square
classes is an isomorphism. Everywhere else away from Σ use good odd
unramified conditions. This also shows each Wλ is unramified outside Σ.

For each occurring λ take a basis of Wλ. For each unordered pair of
distinct basis vectors fix an ordering, representative cocycles a,b
and a continuous cochain γ with

    γ(gh) = γ(g) + γ(h) + B(a(g), g b(h)).

Existence follows from local Kummer isotropy and injectivity of the
Brauer local-global map, applied to any one twist in that profile.
Arrange γ unramified outside Σ by adding the quadratic character of
the product of its extraneous ramified primes. At these odd primes
inertia fixes V and the cocycles vanish on inertia, so the restriction
of γ there is a character and there is only one nonzero binary tame
character. See the [first moment argument](../mean-radical/README.md)
for details.

Take a common finite Galois quotient Γ carrying the action on V, all
these functions and the multiquadratic data giving λ at primes. One
may use Q(ζ₈) and the square roots of the signed odd primes ℓ* =
(−1)^((ℓ−1)/2)ℓ at Σ by quadratic reciprocity. Take the quotient cut
out by these data, unramified outside Σ. Indeed inertia there fixes
V, all cocycles vanish on it and the cochain law shows that multiplying
on the right by inertia changes no values. The common right stabilizer
contains all conjugates of these inertia groups.

Let X be the elements of Γ acting by three-cycles. For σ in X put
T = σ on V and record a vector F(σ) with coordinates λ(σ) and, for
every chosen pair across all profiles,

    ψ(σ) = γ(σ) + B((T−1)⁻¹a(σ), b(σ)).

These are class functions by [Morgan, Definition 3.1 and Remark 3.2](https://api.repository.cam.ac.uk/server/api/core/bitstreams/cd15c83e-4515-41c7-b6bc-daf3c3b6f2c3/content#page=13).
For d in D put F(d) equal to the sum of F(Frobₚ) over p dividing d,
using the empty sum for 1. Write Lλ(d) for the ψ block for profile λ.

## 2. Why products give no new labels

Let J be the subgroup acting trivially on V and killing all chosen
cocycles. On J the vector χ consisting of the local characters and
the γ coordinates is a homomorphism to a binary space. Write A = χ(J).

For σ in X, its cube belongs to J since 1+T+T² = 0. The local
characters are unchanged by cubing. Writing x = a(σ), y = b(σ),
the two successive uses of the cochain identity give

    γ(σ³) = γ(σ) + B(x,Ty) + B(x+Tx,T²y)
          = γ(σ) + B(x,Ty) + B(x,y)
          = γ(σ) + B(Tx,y) = ψ(σ).

Here T⁻¹ = T² and (T−1)⁻¹ = T in characteristic two.
Consequently F(σ) belongs to A. Conversely, for j in J,

    F(jσ) = χ(j) + F(σ).

The action on V and all cocycle values are unchanged. Thus the image
is exactly A and every fiber has the same size by left translation.
Every product label occurs at a prime by Chebotarev, with relative
prime density 1/|A|. In particular there are fresh single primes for
every occurring local profile. This step uses the cube identity even
when γ does not vanish on the kernel of the cocycles.

## 3. Comparing the pairings at a nontrivial local profile

Let P(d) be the Cassels–Tate matrix on Wλ for d of profile λ.
We claim P(d) + Lλ(d) is constant in this profile. The statement is
entrywise above the diagonal. Alternation fills the rest.

First take coprime d,e of this profile. Choose a fresh inert prime t
with λ(t) = λ, with et a local square at all primes dividing d, and
dt a local square at all primes dividing e. This is possible by
Chebotarev. Start with an element realizing the desired profile and
three-cycle in the compositum of the two-torsion field and the local
character fields at Σ. The additional signed square roots for the
primes dividing de are independent over that compositum. Every
nonempty product ramifies at some such prime, while the compositum
is unramified there.

Now D₀ = d · e · t has profile λ. Compare it to
Eᵈ by twisting by et and to Eᵉ by twisting by dt. In the first
application of [Morgan, Proposition 3.3](https://doi.org/10.1112/plms.70066)
the exceptional set is Σ together with primes dividing d. The twisting
character is trivial there and its ramified primes elsewhere act
without fixed vectors on V. The second application uses e instead.
The same cocycles and cochains work because the Selmer subgroup and
the Weil pairing are identified. Therefore

    P(d) + P(D₀) = Lλ(e) + Lλ(t)
    P(e) + P(D₀) = Lλ(d) + Lλ(t).

Adding gives the claim. For overlapping d,e compare each to a third,
disjoint prime with the same profile. This avoids conflicting local
conditions at a shared prime. Thus the actual table is a function
of F(d), even though a single comparison with the original E would
not be justified for an arbitrary profile.

## 4. Ordering the products by size

The density δ of I among primes is 1/3 for S₃ and 2/3 for C₃.
For each character η of A take the multiplicative function supported
on D with value η(F(d)). It is bounded by one and frobenian on primes
by §2. Its prime mean is δ for the trivial character and zero otherwise.
By [Loughran–Matthiesen, Lemma 2.8](https://ems.press/content/serial-article-files/48228?nt=1#page=14)
the number of d ≤ X in D is asymptotic to C X(log X)^(δ−1) with
C positive. The nontrivial character sums are little-oh of this
quantity. In fact even an O(X/log X) estimate for prime mean zero
suffices. Fourier inversion on A gives relative density 1/|A|
for each product label. Together with §3 this gives the proposed
distributional equality for tables.

For example the [radical tail bounds](../radical-tail/README.md)
extend to these products. In each profile, left translations by squares
of elements fixing V preserve the profile and translate the pairing
by the same evaluation forms as in that argument. Its offset bounds
apply to each profile separately, hence to their mixture. As before
this only bounds the upper density of high ranks, since rational points
are contained in the radical.

## 5. The conductor-389 formula without congruence restrictions

Take the [curve and quartics](../same-pairing/README.md) of the 409
and 769 comparison and Σ = {2,389,∞}. For any d in D use the quartics
d gᵢ. The model with integral coefficients displayed in that note was
for p ≡ 1 mod 8. Here use the quadratic twist by the square class d,
with the short model from the scaled invariants. In PARI this means
passing quaddisc(d) for d > 1.

Every p in I satisfies (p/389) = +1. A three-cycle fixes the discriminant
field Q(√389) and 389 ≡ 1 mod 4. Only the 2-adic condition requires a
new check. The original unit upper bound still holds. The unique
prime over 2 forces even valuation by norm. At the added inert primes
the whole local cohomology group is zero. At 389 use the original
local condition.

For g₁ substitute x=2u, z=1. The value is 8 times
2u⁴+2u²+3u+1, which has a simple 2-adic root u ≡ 9 mod 16.
For g₂ the value at (2u,1) is 4 times 4u⁴−8u²+2u+1, representing
all odd residues modulo eight at u=0,1,2,3. Hence both d g₁ and
d g₂ have 2-adic points. They represent the same independent classes
as before, and d g₃ represents their sum by the cubic invariants.
Thus the common two-dimensional space persists across all four
profiles.

At each p dividing d let rₚ be the unique root of g₁(x,1) modulo p.
Indeed p is odd, different from 389 and 3 (the cubic has a root
modulo 3). The discriminant of g₁ is 256·389. Frobenius on the three
pair partitions of its four roots is a three-cycle, by the cubic
resolvent, so on four letters it is a three-cycle with one fixed
root. Equivalently the monic quartic resolvent is
Y³−4Y²−32Y−16 for the three pair-product sums. At Y = −2X this is exactly
−8 times X³+2X²−8X+2.

As in [Fisher's formula](https://antsmath.org/ANTSXV/papers/ANTS-XV_fisher.pdf#page=3),
after dropping the global constant d from the Hilbert product the
quadratic form is −4z(x+2z)/9. Each dividing p contributes
(−(rₚ+2)/p) using a Hensel lift and valuation one of d.
At 2 the root above gives −8(u+1)/9, equal to −5 up to local
squares. Thus the dyadic factor is (d,−5)₂ = (−1)^((d−1)/2).
All other factors are trivial by the unit argument of the preceding
note. The minus signs cancel, leaving

    Cassels–Tate sign = ∏_{p|d} ((rₚ+2)/p).

**A negative product forces rank zero.** A positive one leaves the
rank ambiguous, as 409 and 769 illustrate. Within every occurring
profile exactly half the products have negative sign in limiting
relative density. To see this first note that the sign is multiplicative
and 41 has trivial profile and negative sign. The table is determined
by F(d). The sign therefore gives a character of A, since two labels
can be realized at distinct primes and multiplied. Translation by
F(41) pairs opposite signs in each profile. This gives a rank-zero subfamily
of size asymptotic to (C/2) X/(log X)^(2/3). This counts the
negative-sign certificate only. The rank-zero set can be larger.

## Verification boundary

[Cube.lean](Cube.lean) in namespace EllipticRank.Cube checks twice,
solve, kill and cubeEntry for the three-cycle calculation, equalFibers
and anyProduct under the stated translation hypothesis, bridge and
commonOffset for the two comparisons, and first, second, root,
residues, localFactor and removeMinus for the dyadic argument.

[models.gp](models.gp) checks every subproduct of 5,7,13,19,41,
then 409 and 769. PARI gives the predicted pairing rank in all 34
cases. Omitting the dyadic factor gives 16 errors. These are finite
controls only. The arithmetic inputs include local and global Kummer
theory, Brauer reciprocity, the twist comparison, quadratic reciprocity,
Chebotarev, the frobenian mean theorem and Fisher's formula. The global
instantiation, including the subspace identification and density
argument, remains on paper. Uniform rank over Q remains open.

Replay the [transcript](verification.log) with PARI/GP and the cached
mathlib checkout pinned in the script.

    sha256sum -c SHA256SUMS
    exp build -- env LEAN_NUM_THREADS=4 bash verify.sh /path/to/mathlib4 | diff -u verification.log -
