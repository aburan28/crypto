# Unbounded distance from the minimizing signs

**Paper argument for review.** Assume the local description and sign realization
in [the inert-twist note](../inert-twists/README.md). The two dimension
inequalities below have conditional Lean proofs. The construction of their
arithmetic inputs remains unverified. All dimensions are over F₂.

Start with any integral monic irreducible cubic f with root θ such that
E₀ given by y² = f(x) has trivial 2-Selmer group over Q. The preceding
note would supply such a starting model for every irreducible two-torsion
representation arising from a rational elliptic curve. That extra assertion
is unnecessary when one already has a starting model.

**Claim.** For each k ≥ 1 there are infinitely many distinct j-invariants
in the pencil, each with k selected collision primes and at most four
additional collision primes. For d = 1 and for every allowed inert prime twist
d, let M(d) count the selected primes at which d is a square. Then

    M(d) − 4 ≤ dim Sel₂(Eᵈ/Q) ≤ M(d) + 4.

All sign vectors occur. The minimum for each model is zero. In particular
the original (d = 1) curve can have distance at least k−4 from **every**
minimizer. Among uniformly weighted sign vectors the mean 2-Selmer
dimension lies between k/2−4 and k/2+4 by summing indicators. These are
averages in specially constructed finite families of local conditions.
There is no implication about average rank ordered by height.

## 1. Independent classes at the selected primes

Write K = Q(θ). Include 2, 3, infinity and every prime dividing disc(f)
in S. Inductively pick distinct primes p outside S splitting completely
in K. Choose a prime ideal P above each p and a generator π with

* π totally positive and congruent to 1 modulo 8 and modulo every odd
  prime in S and every earlier selected prime, throughout K,
* every earlier class λᵢ defined below locally square everywhere above p.

For existence take the normal closure over Q of the compositum over K of
the narrow ray class field for that modulus and the quadratic extensions
obtained by adjoining square roots of the earlier λᵢ. Complete splitting
by Chebotarev suffices. Triviality of the ray class of P supplies π by
the ray class field theorem. Its ideal is integral and its norm is +p.

Put λ = p/π. Its norm p² is square. At S and all earlier primes it is
locally square since the norm p also satisfies the congruences, and at
later primes it is locally square by construction. Its ideal is the
product of the two other primes above p. Thus the valuation bits at p
are (0,1,1) with P first. Elsewhere they vanish. Write eₚ for the
quadratic character bit of λ at P. These classes are independent by
their disjoint nonzero valuation bits.

## 2. Prescribing the *untwisted* gap signs

Let τ = Tr(θ). For each selected p let z be the old root corresponding
to P and x,y the other two roots, using the local split algebra. For
w = aθ+bθ² the index factor is

    H(a) = Norm(a + b(τ−θ)).

To make x,y collide, impose a ≡ −b(x+y) modulo p. The gap from the
isolated root to the pair then equals

    (ax+bx²) − (az+bz²) = −b f′(z)   modulo p.

Choose a positive b divisible by 8 and all odd primes of S, prescribing
a nonzero residue at each selected p so this gap has character eₚ.
This is CRT. Extra factors of b cause no problem. Require a ≡ 1 modulo
8 and each odd prime dividing b. Lift each collision prescription modulo
p² to give valuation exactly one, avoiding the unique bad lift.
The three residues of τ−θ are distinct there. The resulting progression
a = a₀ + Wn has W supported precisely at the primes dividing b and the
selected primes, with exponent two at the latter. Take large positive n
to preserve the real ordering. The old roots stay distinct at all primes
outside S, so the collision primes are exactly the divisors of H(a)
outside S. In particular there are no triple collisions.

Set P₀ equal to the product of the selected primes. The polynomial

    F(n) = H(a₀ + Wn) / P₀

has integral coefficients by the constant term and P₀ | W. It is
irreducible over Q since τ−θ generates K and the substitution is affine
with nonzero slope. It has no fixed prime divisor. At primes dividing b
the numerator is a unit. At selected primes the numerator has valuation
one throughout. At every remaining prime the degree is three with
nonzero leading coefficient, and the prime exceeds three. This also
gives primitivity.

Apply [Booker–Browning, Theorem 1.1 and Table 1, row 3 column 1](https://arxiv.org/pdf/1511.00601#page=2)
to this single cubic for fixed k and fixed prescriptions. Infinitely many
values are squarefree with at most four prime factors. Denote the set of
these remaining primes by J and its size by r. All collisions now have
separation valuation one. The nonconstant j argument from the preceding
note applies since b is fixed and nonzero. No uniformity in the sieve
constants as k varies is required.

## 3. Counting what survives

Use the relaxed space R of §4 of the [preceding note](../inert-twists/README.md).
Denote the valuation and isolated-unit maps by t,z at selected primes and
u,v at J. They satisfy

    t(X)·z(Y) + u(X)·v(Y) = z(X)·t(Y) + v(X)·u(Y).

The joint kernel is zero because such classes lie in the original Sel₂(E₀).
Each λᵢ belongs to R by the local checks in §1, and has t the i-th unit
vector, z equal to eᵢ times that vector and u = 0. Its v is unrestricted.

For a fixed twist the solution equations are z = δt and v = gu with
coordinatewise multiplication. Here δᵢ agrees with eᵢ precisely when d
is square at the selected prime. Thus there are M(d) matches.

* **Lower bound.** Span the matching λᵢ. They already satisfy the
  selected conditions. Killing v costs at most r dimensions and leaves
  solutions because u = 0.
* **Upper bound.** Record the matching t coordinates and all u coordinates
  of a solution Y. If these records vanish then v(Y) vanishes too.
  Pair with each λᵢ. The equality reduces to
  (δᵢ−eᵢ)tᵢ(Y) = 0. All mismatched t bits vanish, hence z vanishes.
  The joint kernel condition gives Y = 0. Thus the record is injective.

The sign minimum and its interpretation as a Hamming distance use
[Inert.distanceFormula](../inert-twists/Inert.lean) and the simultaneous
inert-prime realization. In particular the estimate on the original
curve uses no randomness assumption. The obstruction to uniform rank
is still the Kummer exact sequence. If rank were bounded by B, the
untwisted examples here would require at least k−4−B dimensions of
Sha[2]. Nothing here establishes or rules out that compensation.

## Evidence

[Signs.lean](Signs.lean) contains EllipticRank.Signs.upper (symmetry,
unit-vector tests and joint detection), lower (a linear lifting of
the matching coordinates with the stated local properties) and gap
(the numerical consequence of a four-prime allowance). All field,
ray class, prime selection, local Kummer and sieve arguments are on
paper. The [replay](verification.log) audits each Lean declaration.

[models.gp](models.gp) checks a small instance using θ³ = −4,
a = 3454883695969 and b = −144. Take π = A+24θ for A = 47,73.
Its norm is A³−55296. At its isolated prime the unit p/π reduces
to 3A² by multiplying out the other two factors. At 2 and 3 the
ratio is square since π reduces to A and p to A³ modulo 8 and 3.
The script checks the diagonal character, the opposite isolated
component and the residual prime by direct residue tests. The first
selected prime has a conjugate pair, so the example uses the more
general local graph of the preceding note. The proof above deliberately
chooses completely split primes. For the example only the isolated
component needs to be square at the other collision.

The single residual prime has both unit bits zero on the test classes.
Thus the test uses the stronger lower bound M. PARI ell2cover gives
3 untwisted and 3,2,2,1,2,1,1,0 over the eight masks. Flipping the
first bit changes 3 to 2. These are finite checks of dimensions,
without a certification of the global family or the Mordell–Weil ranks.

    sha256sum -c SHA256SUMS
    exp build -- env LEAN_NUM_THREADS=4 bash verify.sh /path/to/mathlib4 | diff -u verification.log -
