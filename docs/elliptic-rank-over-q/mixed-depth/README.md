# Simultaneously large finite-depth bounds at two and three

**Claim for independent review.** For each k ≥ 1 there is an explicit
elliptic curve E/Q with the following property. For every m ≥ 1 and
D ≥ 0 a positive lower density of signed squarefree d, ordered by |d|,
satisfy all of

    rank Eᵈ(Q) = 0,
    Sha(Eᵈ/Q)[2^∞] ≅ (Z/2^(D+1))^(2m),
    dim_F₃ Sha(Eᵈ/Q)[3] ≥ k.

In particular the 2,4,…,2^(D+1) Selmer rank bounds all equal 2m and
the 3-Selmer bound is at least k. The next 2-power bound is zero.
This combines the [fixed-depth obstruction](../finite-depth/README.md)
and the [mixed obstruction](../mixed-descent/README.md) on the same
twists. The base depends only on k. D can even be chosen after seeing
the base, before drawing the twist. There is no assertion about a
depth chosen separately for each d, or higher 3-power descents.
Uniform boundedness of rational rank remains open. [pcc:unverified]

## A base with no rational two-isogeny

Let M be the product of k distinct primes 1 modulo 30, available by
Dirichlet. Put A=3−17M and use the equations

    E   y² + Axy + y = x³,
    F   y² + Axy + y = x³ − 5Ax − A³ − 7.

The tangent y=0 at (0,0) is a flex. The kernel of φ:E→F consists of
the origin and (0,0),(0,−1), by the [Vélu calculation](../mixed-descent/README.md#the-direction-of-3-descent)
with B=1. Write Δ=A³−27. The discriminants are Δ and Δ³. Both curves
are good at 2,3 since A is even and 1 modulo 3. At p dividing Δ we
have p≥5 and both c₄ invariants A(A³−24), A(A³+216) are units.
The models are minimal with multiplicative reduction.

The nonzero 2-torsion abscissas are roots of 4x³+(Ax+1)².
Since A≡1 modulo 5 there are no roots modulo 5. The leading
coefficient is a unit there. The cubic is irreducible and its
discriminant 16Δ is negative, giving Galois group S₃. Twisting leaves
this action unchanged.

## Choosing local characters

Take squarefree d with d≡1 modulo 24. At every p dividing M impose
a square unit. At every other prime dividing Δ impose a nonsquare
unit, including 17. At any extra finite places required by the
distribution theorem prescribe square units. All these conditions
are compatible by the Chinese remainder theorem. Either sign of d
is available with positive density by the squarefree sieve in a
reduced residue class. The local choices exclude d=1 and d=−3.

Choose the real sign making the global root number +1. Indeed d is
a fundamental discriminant coprime to the conductor N of E. The
[quadratic twist formula](https://math.vanderbilt.edu/rolenl/ModularFormsLecture26.pdf#page=2)
gives w(Eᵈ)=w(E)χ_d(−N). The finite choices fix χ_d(N) and the real
sign fixes χ_d(−1). Denote this pool up to height H by U(H).

## The contribution at three

At each bad prime −c₆(E)≡−27 modulo p. Thus E is split exactly
when −3 is a square, equivalently p≡1 modulo 3. The factorization

    Δ = −17M (A²+3A+9),   A²+3A+9 = 27−17M(A+6)

separates the bad primes. Every prime of the second factor has
A/3 a primitive cube root modulo p, hence is 1 modulo 3.
The primes of M remain split. The nonsquare twist **makes 17 split**
and makes all primes of the second factor nonsplit. The extra split
place is important.

For the local cokernel to kernel ratio of φᵈ use
[BKLOS, Propositions 10.2, 10.4, 10.6 and Lemma 10.8](https://arxiv.org/pdf/1709.09790#page=15).
Each split place gives 3 by the quotient of j-valuations. Other
primes away from 3 give 1, including newly ramified good primes of
type I₀*. Both curves have good reduction at 3, so the differential
factor there is at least 1. The real factor is at least 1/3.
The kernel characters for φᵈ and its dual are χ_d and χ_dχ_{−3}.
Both are nontrivial. In particular neither curve has rational
3-torsion. By [Cassels's formula, (9.2)](https://arxiv.org/pdf/1709.09790#page=14),

    dim Sel(φᵈ) − dim Sel(dual φᵈ) ≥ (k+1) − 1 = k.

Once Eᵈ has rank zero so does Fᵈ. The quotient Fᵈ(Q)/φᵈEᵈ(Q)
is killed by three and is a quotient of a finite group of order
prime to three. Thus isogeny Kummer injects Sel(φᵈ) into Sha(Eᵈ)[3].
This step uses the same twist as the two-power descent.

## Distribution within the same local family

Use [Smith II, Theorem 2.14, Case 2.13 and Example 3.3](https://arxiv.org/pdf/2207.05143#page=10)
on E[2^∞]. The conditioning matters. Applying an unconditioned density
to the intersection with U(H) would be insufficient.

1. Include infinity, 2, 3 and all bad primes in V₀. Use the local
   vector above. Every quadratic character is admissible. Since all
   specified finite classes are units and the character is trivial at
   2, the height in Definition 2.2 is exactly |d|. There is one signed
   squarefree representative per character.
2. The S₃ case is covered by Example 3.3. Every twist is favored in
   Definitions 2.4 and 2.7. The only submodules T of E[2] are zero
   and E[2]. In both cases (E[2^∞]/T)[2] is isomorphic to E[2],
   using multiplication by two in the second case. Thus every local
   factor of the comparison ratio is one.
3. The parity character in (2.4) is the sign of the permutation
   written additively. Only a transposition fixes a space of odd
   dimension. For the chosen vector the parity is even by
   [Dokchitser–Dokchitser, Theorem 1.4](https://arxiv.org/pdf/math/0610290#page=2)
   and the alternating Cassels–Tate pairing on the finite quotient
   of the 2-primary Tate–Shafarevich group by its divisible part.
   Full S₃ action leaves no rational two-torsion to subtract.
4. Write Rᵢ for the dimension of the image of Sel at 2^(i+1)
   under multiplication by 2^i in the 2-Selmer group. Take the
   entire sequence R₀,…,R_D equal to 2m, followed by zeros.
   Its relative limiting probability is

       2 · mass(constant,m,D)

   in the notation of [Depth.lean](../finite-depth/Depth.lean).
   Indeed the initial alternating nullity law is the limit through
   *even* sizes, hence twice the parity-averaged even mass. Each of
   the D stays requires the zero alternating matrix, with probability
   2^(-m(2m−1)). The drop has probability ∏_{j=1}^m (1−2^(1−2j)).
   Zero is absorbing. These probabilities refer only to the
   two-power tower. The 3-isogeny estimate holds throughout the pool,
   so no independence of Selmer groups at different primes is used.

Kummer gives rank zero from R_{D+1}=0. In that case Rᵢ counts the
binary dimension of 2^i Sha[2^(i+1)]. The vanishing at D+1 excludes
all elements of order 2^(D+2) or greater, so the 2-primary group is
finite by finiteness of Sha[2] and induction on exponent. The number
of cyclic factors of length at least i+1 equals Rᵢ. All 2m factors
therefore have length D+1. This deduction does not assume finiteness
of Sha at other primes.

## Verification boundary

In [MixedDepth.lean](MixedDepth.lean) the namespace is
EllipticRank.MixedDepth. The [audit](verification.log) checks seven
theorems and five definitions, rebuilding the finite-depth dependency.

| Declarations | Scope |
|---|---|
| discr, models, factor, negative, noRoot | Polynomial identities, sign of the discriminant and binary torsion cubic test modulo 5. |
| sample, Law, Outcome, winners | Definitions of the conditional law and counted sets. |
| joint | Given Inputs, the profile forces rank zero and the lower bound at three. |
| density | Under Law and Inputs, for all large H the count is at least H times 2^(-m(2m−1)(D+1))/(18C), with H ≤ C times the pool size. |
| obstruction | Under the same hypotheses, taking m=k+1 gives a witness for any D whose initial bounds and 3-obstruction are at least k. |

The construction of Inputs and Law from arithmetic, the interpretation
of the integer discriminant formula, the Galois action, the local
factors and the invariant factors of Sha are paper arguments. The
formal transfer is conditional. The density constant can depend on k,
m, D and the base. No growing-depth limit is claimed. [pcc:unverified]

## Independent local and rank checks

[PARI/GP](local.gp) constructs the quotient from the point of order
three and compares its j-invariant. It checks local factors on the
first five products of 31, 61, 151, 181, 211. The original prediction
of ratio one at 17 failed. The corrected ratios over the old bad
primes are 9, 27, 81, 243 and 729. Changing the square class at 31
removes its factor of three in every example. The opposite real sign
with the same specified finite classes gives root number −1.

For A=−524 the first twist d=−743 returned the inconclusive interval
[0,2]. For d=−1943 [ellrank](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ellrank)
returned [0,0,2] in the first three fields. This gives rank zero and
a two-dimensional contribution from Sha[2] modulo doubles of Sha[4].
The two rational torsion orders are one. The Tamagawa products are
4 and 36. The real kernel is trivial for this negative twist, and the
factor at 3 is at least one, so the 3-isogeny estimate gives at least
two independent classes in Sha[3]. This is one finite check. It does
not verify the distribution or arbitrary-depth statement. [pcc:unverified]

    sha256sum -c SHA256SUMS
    exp build -- env LEAN_NUM_THREADS=4 bash verify.sh /path/to/mathlib4 | diff -u verification.log -
