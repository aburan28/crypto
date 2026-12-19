# A class group bound for rational rank and the cost of removing ramification

Fix p = 23. We use number fields attached to E/Q only as auxiliary objects. The rank throughout is that of **E(Q)**.

**Paper result.** One radical suffices to absorb the tame ramification caused by arbitrarily many split multiplicative primes with component orders divisible by 23. This gives a rank bound from a class group of bounded field degree. The uncorrected class group dimension can grow arbitrarily large even on rank-zero curves. Retaining selected Frobenius evaluations gives a sharper bound. On a family constructed below these evaluations, the class group and the root number determine the 23-Selmer dimension exactly.

The uniform rank question remains open. The linear steps and some algebra are checked in [Unramified.lean](Unramified.lean). The arithmetic arguments, including existence of the rank-zero twists and the class group interpretation, are on paper. No priority claim is intended.

## The bound for every E/Q

Let M = E[p] over an algebraic closure, K = Q(M), and T the primes q ≠ p of split multiplicative reduction with p dividing the minimal discriminant valuation. Define

    a = product of q in T,     D = K(a^(1/p)),     Γ = Gal(D/Q),
    C = Hom_Γ(Cl(D)/p Cl(D), M),                  c = dim C.

All dimensions are over Fₚ. The empty product is 1. The Weil pairing puts μₚ in K, so D/Q is Galois, with degree at most 23 · |GL₂(F₂₃)| = 6,144,864. These fields can be very large. This construction is an arithmetic bound, with no claim of practical computation.

At q in T choose a prime w of D above q. Tate uniformization specifies a line μₚ in M relative to that choice. Send a character h in C to h([w]) modulo this line. Let ev collect these maps, and put

    b = dim ker ev = c − rank(ev).

The kernel is independent of the choices by equivariance. Write s for dim Sel₂₃(E/Q) and d for dim E(Q₂₃)/23E(Q₂₃). Then

    rank E(Q) ≤ s ≤ b + d ≤ b + 2,                |T| ≤ c + d.       (1)

Here is why the correction matters. For each k there exist curves with rank zero, |T| = k and c ≥ k−1. On the family below, b ≤ s ≤ b+1. For the rank-zero examples with root number +1 this gives

    dim Sha(E/Q)[23] = 2⌈b/2⌉.                                       (2)

This leaves two possibilities as k increases. The evaluations remove unboundedly many dimensions, or the 23-torsion dimensions in Sha are unbounded, possibly both. We have not settled which holds. Subtracting |T| without measuring the rank of the evaluations is unjustified.

## Restriction and descent

By [Mazur's isogeny theorem](https://arxiv.org/pdf/2209.03153#page=1), M is irreducible over Q and E(Q)[23] = 0. In particular the Kummer exact sequence gives s = rank E(Q) + dim Sha(E/Q)[23]. The local group E(Q₂₃) has an open copy of Z₂₃. Its quotient by 23 has dimension 1 + dim E(Q₂₃)[23] ≤ 2 since the local field lacks μ₂₃. We use the standard local theory in [Silverman, Chapters IV and VII](https://www.math.ens.psl.eu/~obenoist/refs/Silverman.pdf).

Restriction from H¹(Q,M) to H¹(D,M) is injective. To see this put G = Gal(K/Q). We have H¹(G,M) = 0. Average cocycles if 23 does not divide |G|. Otherwise a unipotent of order 23 and a conjugate with different fixed line supply all elementary upper and lower unipotents in the basis along the two lines. Their products include −I. A cocycle on G is then a coboundary by comparing its values at (−I)g and g(−I). Now Gal(D/K) has order 1 or 23 and any equivariant homomorphism from it to M vanishes by irreducibility. Inflation-restriction gives H¹(Γ,M) = 0 and the asserted injectivity.

There is a useful converse when Γ contains a central scalar z acting by −I on M. In this sentence and the next paragraph write z also for a lift to the absolute Galois group. For a Γ-equivariant character φ of the absolute Galois group of D, define

    cφ(g) = 12 φ(g z g⁻¹ z⁻¹).

The argument of φ fixes D. The commutator product rule makes this a continuous cocycle and its restriction is φ, since 2 · 12 = 1 in F₂₃. The same central calculation gives uniqueness modulo coboundaries. By [unramified class field theory](https://math.mit.edu/classes/18.785/2021fa/LectureNotes28.pdf), C therefore corresponds in this case to the classes in H¹(Q,M) unramified after restriction to D. There are no real places of D. Use the Artin convention sending a prime to arithmetic Frobenius. Switching conventions preserves every vanishing test.

## Local analysis for (1)

We use the Kummer and local duality framework of [Prasad and Shekhar, §3](https://arxiv.org/pdf/1912.12928#page=5) and [Mazur and Rubin, §1](https://arxiv.org/pdf/math/0512085#page=4). At q ≠ p, the local Kummer image equals the unramified condition when the Tamagawa number is prime to p. In fact the component group gives no obstruction to dividing by p over the maximal unramified extension in this case for nonmultiplicative reduction, since the geometric component order is at most four for additive reduction. For nonsplit multiplicative reduction the rational components have order at most two, so a rational point can first be moved to the identity component by subtracting a rational p-multiple. Division on the connected special fiber and formal group then gives the required unramified preimage. The same reasoning applies to the remaining split primes with component order prime to p. Equality follows since both spaces have dimension dim M^(G_q), by the local group structure and the coinvariants of Frobenius on inertia invariants. Here G_q denotes the local absolute Galois group.

At q in T the [Tate curve description](https://www.math.ens.psl.eu/~obenoist/refs/Silverman.pdf) identifies E(Q_q) with Q_q* modulo the Tate parameter raised to integer powers. That parameter has valuation divisible by p, so its p-th roots lie in an unramified extension by Hensel lifting. In particular M is unramified. Over K the restriction of any local cohomology class is an additive character. Its wild inertia image is zero and its tame inertia image has exponent dividing p. Since v_q(a) = 1 and K is unramified here, D/K has ramification index p by Eisenstein. This kills the entire tame inertia image.

For a local Kummer class, take a representative in Q_q* and a p-th root of that representative as division point. Its displacement lies in μₚ. Thus after restriction to D the projected Frobenius evaluation vanishes at every selected prime, even when q ≡ 1 modulo p. Only the forward implication is used here.

Write S for the 23-Selmer group. Its kernel of localization at 23 has dimension at least s−d. It injects into ker ev by the preceding analysis and class field theory, proving the first inequality chain in (1).

For the other bound let U be the Selmer group with the conditions at T replaced by the full local cohomology groups. The dual structure has zero conditions there. The ordinary Kummer conditions are self-dual and M is self-dual with Tate twist. Subtract the ordinary [Greenberg–Wiles formula, equation (2.3)](https://arxiv.org/pdf/1910.07319#page=12) from the relaxed one. Local duality gives

    dim U − dim(dual strict group) = Σ_{q in T} dim E(Q_q)/pE(Q_q) ≥ |T|.

The last inequality follows from the Tate valuation modulo p. Localization of U at 23 still has image of dimension at most d. Its kernel injects into C, by the ramification calculation even for the relaxed classes. This gives the second inequality in (1).

## A family with an exact local comparison

Fix k ≥ 0. Select k distinct primes q > 5, q ≠ 23 and q not congruent to 1 modulo 23. To find another above n, some prime factor of 23·n!−1 must be different from 1 modulo 23, and all its prime factors exceed n. Put m equal to their product. Choose a positive integer u by CRT so that u is coprime to m and

    B = 2 + m²³u ≡ 1 mod 30,         B ≡ 0 mod 23.

These conditions are compatible because m is a unit modulo 690. Use the model

    y² = x³ − 3x + B,       Δ = −432m²³u(4+m²³u),       c₄ = 144.

At the selected primes the reduction is multiplicative of type I₂₃. The cubic is irreducible modulo 5 by testing its five values. Thus the curve and all its quadratic twists have no rational 2-torsion. At 2 and 3 the invariant j = 6912/(4−B²) is integral, since the denominator is odd with 3-adic valuation one. At 23 the reduction is good supersingular. The curve there is y² = x³−3x, and pairing x with −x gives trace zero since −1 is a nonsquare.

Twist locally by units at the selected primes to make all of them split. At every other multiplicative prime twist by a ramified character, giving additive potentially multiplicative reduction. These other primes are ≥ 5 and distinct from 23. Keep the twist a local square at 2, 3 and 23. Weak approximation gives a single rational square class satisfying these finitely many conditions. New bad primes have potentially good reduction. Thus T consists of exactly the chosen k primes. The same properties hold after any further twist by local squares at 2, 23 and every bad prime.

### Identifying the kernel

For these curves, Gal(K/Q) contains −I already in inertia at 23 by [Serre, Proposition 13 on good supersingular reduction](https://static1.squarespace.com/static/57bf2a6de3df281593b7f57d/t/600db4f1676f6519410f71e9/1611511026377/serre_1972_translation.pdf#page=21). The inertia image on M is cyclic of order 528. The element −I lifts to a central involution in Γ. In fact its determinant is 1, so it acts trivially on μ₂₃ and commutes with Gal(D/K), a subgroup of μ₂₃. The inverse image of {I,−I} is therefore abelian of order 2 or 46 with a unique involution above −I. Uniqueness makes it central, and taking an odd power of an inertia lift puts it in inertia.

Consequently every h in C comes from a unique global cohomology class. Check its local conditions.

1. **At 23**, the restriction to inertia factors through the finite inertia image in Γ, since the character is unramified over D. The central involution kills H¹ of that image. The class is therefore unramified over Q₂₃ and is zero since M has no inertia invariants. Also d = 1.
2. **Outside T and 23**, potentially good reduction has finite inertia image of order dividing 24 on M, by the automorphism bound for the good special fiber. Passing from K to D adds no inertia there because a is a unit. Hence averaging gives zero H¹ on this inertia image. At a prime where a ramified twist changed multiplicative to potentially multiplicative additive reduction, inertia contains −I on M. Indeed a tame generator acts by minus a unipotent, whose 23rd power is −I. Again the class is unramified over Q_q, precisely the Kummer condition. The real place contributes nothing for odd p.
3. **At q in T**, the local Tate parameter has valuation 23. All units are 23rd powers because q ≠ 1 modulo 23, so the parameter is a 23rd power locally. The module splits as μ₂₃ ⊕ F₂₃ and the Kummer image is the entire H¹(Q_q,μ₂₃) summand. This follows directly from Tate uniformization and Kummer theory for the multiplicative group. Projection to the other summand gives a scalar character. Any such character is unramified because the residue field has no 23rd roots of unity other than 1, by local reciprocity. Its value on Frobenius over D is its value over Q_q times the residue degree f. Here K is locally cyclotomic of degree dividing 22 and D/K is totally ramified. Thus 23 does not divide f. The value is zero exactly when the Kummer condition holds. This last inference would fail if f were a multiple of 23.

This identifies ker ev with the 23-Selmer classes vanishing at 23. It gives b ≤ s ≤ b+1. This converse uses the special local hypotheses. Formula (1) only uses the forward implication.

### Passing to rank zero and recovering the missing bit

For the curve just constructed, with conductor N, choose further twists by signed squarefree d′ locally square at 2, 23 and all bad primes. The [coprime twist root number formula](https://math.vanderbilt.edu/rolenl/ModularFormsLecture26.pdf#page=2) gives w(Eᵈ′) = w(E)χ_d′(−N). The finite conditions fix χ_d′(N)=1, so choose the sign of d′ to make the root number +1. We can even prescribe d′ ≡ 1 modulo 8 and every specified odd prime. This leaves positive density by the squarefree count in a coprime progression.

[Smith I, Assumption 1.1(1) and Theorem 1.2](https://arxiv.org/pdf/2207.05674#page=3) apply to this fixed base because it has no rational 2-torsion. Outside a density-zero set the 2∞-Selmer corank is zero or one. By [Dokchitser and Dokchitser, Theorem 1.4](https://arxiv.org/pdf/math/0610290#page=2) it is even on the chosen twists. Hence the rank is zero on a positive density of twists for each fixed k. Since d = 1 in (1), these give c ≥ k−1 with rank zero.

Apply the same parity theorem at 23. The parity of s agrees with the 23∞-Selmer corank. Indeed the divisible part of Sha contributes its corank to the 23-torsion dimension, while the remaining finite 23-primary part has even 23-torsion dimension by the [alternating Cassels–Tate pairing modulo the divisible subgroup](https://arxiv.org/pdf/math/9911267#page=1). Thus s is the unique integer in {b,b+1} of parity determined by the root number. At rank zero and sign +1 this is (2). This argument does not assume finiteness of Sha.

## Verification record and limitations

All checked declarations are in [Unramified.lean](Unramified.lean) under `EllipticRank.Unramified`. The [transcript](verification.log) uses a three-axiom allowlist.

| Declarations | Lean statement and hypotheses |
| --- | --- |
| `delta_mul`, `twice`, `extend`, `centralKill` | Commutator formula, inverse of two, extension of an equivariant character and coboundary for a cocycle vanishing on the subgroup. Assumes the specified central coset and action. Continuity follows separately from the formula. |
| `rawLower`, `filteredUpper`, `rankBound` | Linear dimension inequalities assuming the duality lower bound, strict injections, rank comparison and the required vanishing tests as appropriate |
| `exactFilter`, `oneDimensionalLoss`, `parityRecovery`, `evenSha` | Given the strict isomorphism, deduce the dimension equation. With a one-dimensional local space and the parity input, recover the unique dimension and apply Kummer at rank zero. |
| `unboundedRaw`, `lostOrLarge` | Quantifier argument given witnesses and the raw lower bound. At t > 2b′+1 either the evaluation rank or s exceeds b′ under the stated hypotheses. |
| `projection`, `droppedDegree` | Scalar projection with a residue degree prime to 23 and failure with degree 23 |
| `modelFactors`, `productResidue`, `primeSupply`, `primeSet` | Integer discriminant identity and unconditional supply of finite sets of the required primes |

The construction of number fields, Galois modules, Selmer and class groups, local identifications, CRT twists, global duality, parity and distribution are external. The Lean theorems do not instantiate those objects.

[controls.c](controls.c) checks the cocycle identity on every pair of elements of the semidirect product of F₂₃² by the sign action. The central element in the quotient has a lift with nonzero translation. With the sign changed to +1, restriction fails for all 528 nonzero translations. The second loop compares the projected Frobenius sum against an independent search modulo changes of coboundary for all nontrivial unit residues q mod 23. It deliberately changes the tested line and inserts a factor of 23 in the degree.

[models.gp](models.gp) checks the CRT models for products 7, 77 and 1001. It tests congruences, irreducibility, trace, valuation, split and nonsplit Tamagawa numbers and a ramified twist. Changing the exponent from 23 to 22 removes divisibility by 23 at each chosen prime. The printed twist representatives impose the chosen splitting locally. They are not claimed to satisfy every global condition. No class group or global rank is inferred from these finite checks.

### Replay

With the cached Mathlib revision pinned by [verify.sh](verify.sh), a C11 compiler and PARI/GP, run from this directory

```sh
set -eo pipefail
sha256sum -c SHA256SUMS
exp build -- env LEAN_NUM_THREADS=4 bash verify.sh /path/to/mathlib4 | diff -u verification.log -
```

**Open step.** A curve-independent upper bound for b would suffice for uniform rank by (1). A bound on c alone is impossible by the examples above. On the constructed family, controlling b also controls 23-torsion in Sha, a stronger requirement than bounding the rank.
