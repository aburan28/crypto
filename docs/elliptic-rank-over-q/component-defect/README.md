# How local components change a division-field rank bound

Fix an elliptic curve E over Q and p = 23. Write Mₙ = E[pⁿ], Kₙ = Q(Mₙ), Gₙ = Gal(Kₙ/Q). For n ≥ 1 form the equivariant character group of the ordinary ideal class group

    Bₙ = Hom_{Gₙ}(Cl(Kₙ), Mₙ),           B₀ = 0.
    d(n,j) = number of cyclic factors of B_{n+j+1} of order ≥ p^{n+1}   (n,j ≥ 0).

**Paper results for review.** With r = rank E(Q), the following test uses a single finite group. Count a bad prime q ≠ p only for split multiplicative reduction with p^{j+1} dividing the minimal discriminant valuation. Add one if E(Qₚ) has a point of order p^{j+1}. Call the sum b(j). Then

    r ≤ 1 + d(n,j) + b(j).

For fixed j, d(n,j) decreases weakly to a limit. The local tests can be dependent, and the sharper bound below counts their joint image. In a rank-two example the rational contribution at j = 0 loses a whole direction, recovered at j = 1. We also derive a proposed eventual formula for **all** elementary divisors using the [shifted comparison](https://github.com/isogeny-labs/crypto/blob/adbc34f0039a987c778c6f4bcac48aa856a81cda/docs/elliptic-rank-over-q/division-tower/README.md) as an additional input. No uniform bound for r follows here. In particular, j can be chosen to make b(j) vanish separately for each E, but no absolute bound for the remaining count is known from this argument.

The formal verification covers abstract implications and the example congruences. The arithmetic and structural inputs are recorded below. For related class-number estimates under different hypotheses see [Sairaiji and Yamauchi](https://arxiv.org/pdf/1603.01296#page=11). We make no priority claim.

## Descent by one level

Put A = E[p∞]. Use the scalar argument in §1 of the shifted comparison. [Mazur's isogeny theorem](https://arxiv.org/pdf/2209.03153#page=1) excludes a rational p-isogeny, so A(Q) = 0 and H¹(Q,Mₙ) identifies with H¹(Q,A)[pⁿ]. Irreducibility and the determinant argument there supply a scalar in Gₙ whose difference from 1 is invertible. The commutator formula and [class field theory](https://math.mit.edu/classes/18.785/2021fa/LectureNotes28.pdf) identify Bₙ with the classes unramified over Kₙ. Under coefficient inclusions Bₙ ⊆ Bₙ₊₁.

In fact p Bₙ₊₁ ⊆ Bₙ. For n ≥ 1 take a cocycle c representing a class in Bₙ₊₁ and g in absolute inertia at any finite prime acting trivially on Mₙ. Its action f on Mₙ₊₁ is I + pⁿU. Write x = c(g) and d = (f−I)x. Then pd = 0 and f fixes d. Thus fᵖ = I on the whole module and

    c(gᵖ) = ∑_{i=0}^{p−1} fⁱx = px + binom(p,2)d = px.

Now gᵖ is inertia over Kₙ₊₁, so this value vanishes. The projected cocycle pc is therefore unramified over Kₙ. The n = 0 case follows from pB₁ = 0. At p = 2 the sum step can fail at n = 1.

Consequently the subspaces

    W(n,j) = pⁿ (B_{n+j+1}[p^{n+1}]) ⊆ B_{j+1}[p]

decrease in n and increase in j. Their dimensions are d(n,j) by cyclic decomposition. For each fixed j they stabilize by finiteness. This gives no effective stopping time. Abstract increasing layers without the adjacent descent property can exhibit jumps that are impossible here.

## Rational test without the asymptotic comparison

Let L be the kernel of the map from E(Q) ⊗ Zₚ to the torsion-free quotient of the p-adic completion of E(Qₚ). By Mordell–Weil and the open formal subgroup at p, L is saturated of rank max(r−1,0). Indeed a point of infinite order has nonzero projection to the free local direction. The [Kummer sequence](https://www.math.ens.psl.eu/~obenoist/refs/Silverman.pdf#page=340) gives maps aₙ from L to H¹(Q,A) by reduction modulo pⁿ, with kernel pⁿL, a₀ = 0 and p aₙ₊₁ = aₙ.

We give finite local targets for a map φ on L such that φ(x) = 0 implies aₙ(x) ∈ Bₙ for every n.

* At p retain the torsion coordinate in E(Qₚ)[p∞]. It is cyclic since otherwise the Weil pairing would give μₚ ⊂ Qₚ.
* Away from p, the formal kernel admits division by p and multiplication by p is surjective on the connected special fiber over the algebraic residue field. Smooth lifting thus gives division by pⁿ in the identity component over the maximal unramified extension. Only the p-part of the component image can matter. By [local reduction theory](https://www.math.ens.psl.eu/~obenoist/refs/Silverman.pdf#page=210), a rational component of order 23 requires split multiplicative reduction. At infinity odd-primary cohomology vanishes.
* For such a split prime q use the valuation coordinate of the [Tate curve](https://www.math.ens.psl.eu/~obenoist/refs/Silverman.pdf#page=455). Put a = ordₚ(v_q(Δ_min)). The p-primary component target is cyclic of order pᵃ. Over the maximal unramified extension the pⁿ-th roots of units are available, as are μ_{pⁿ}. The Tate parameter has valuation v_q(Δ_min), so adjoining its pⁿ-th root for Kₙ gives ramification index p^{n−min(n,a)}. For a representative of valuation k, divisibility over the unramified extension of this local Kₙ is equivalent to

      pⁿ | p^{n−min(n,a)} k    ⇔    p^{min(n,a)} | k.

  Changing the representative by a power of the Tate parameter preserves the test. This is exactly the unramified Kummer condition since the torsion is rational over Kₙ.

Write J = im φ and m(j) = dim over Fₚ of pʲJ/p^{j+1}J. This is at most b(j), since the dimension equals that of (pʲJ)[p], which injects into the corresponding subgroup of the product of cyclic targets.

Label x mod pL by pʲφ(x) mod p^{j+1}J. Equal labels for x,y give a z in L such that pʲφ(x−y−pz) = 0. Hence a_{n+j+1}(pʲ(x−y−pz)) belongs to B_{n+j+1}. Its pⁿ multiple is a₁(x)−a₁(y), in W(n,j). Inside each label the differences from a fixed representative are distinct since a₁ embeds L/pL. Counting gives

    rank L ≤ d(n,j) + m(j) ≤ d(n,j) + b(j).

This gives the stated rational test on paper. It does not require a finiteness assumption on Sha or the comparison of infinite groups below.

## Eventual elementary divisors of the full group

For this section take as paper inputs §§2–4 of the shifted comparison. Let R be the everywhere locally trivial subgroup of H¹(Q,A), D its maximal divisible subgroup, and X = ⋃ Bₙ. The shifted union there is the same X since each Bₙ occurs inside the corresponding shifted group, itself contained in a later B. The inputs are D ⊆ X, X/D finite, and

    t = corank D,     r + h = t + δ,    δ ∈ {0,1},    δ = 1 if r > 0,

where h is the corank of Sha(E/Q)[p∞]. Use a **new** L = TₚD, free of rank t with projections aₙ onto D[pⁿ] of kernel pⁿL.

For each x in L, at every finite place v the unique global Mₙ-valued lift of aₙ(x) is locally a boundary from a unique element of A(Qᵥ)/pⁿA(Qᵥ), by the multiplication sequence and local triviality in H¹(Qᵥ,A). The transition on these inputs is reduction. Indeed multiplying a p^{n+1}-division point by p gives a pⁿ-division point of the same input. Local torsion is finite, so these compatible inputs specify a single yᵥ ∈ A(Qᵥ). All maps are additive and Zₚ-linear.

Take the component maps above on these yᵥ. At p quotient the torsion target by the subgroup of points whose boundaries are unramified over Kₙ at **every** level n. This refinement keeps the target cyclic and avoids assuming that all local torsion is detected. Write φ, J and m(j) for this new map, image and dimensions. By the local equivalences,

    Λₙ = {x ∈ L | aₙ(x) ∈ Bₙ},         ⋂ Λₙ = ker φ = Λ.

These lattices decrease by adjacent descent and contain Λ of finite index. Hence Λₙ = Λ for all sufficiently large n. By the structure theorem over Zₚ let a₁′,…,aₜ′ be the elementary divisor exponents of L/Λ ≅ J, padded by zeros. The exponents are bounded by the largest length of the local targets. Then m(j) counts aᵢ′ > j.

Divisible groups are injective, so X = D ⊕ H₀ with H₀ finite. Some B_N contains H₀, hence for large n

    Bₙ ≅ H₀ ⊕ Λ/pⁿL ≅ H₀ ⊕ ⨁ᵢ Z/p^{n−aᵢ′}Z.

Indeed Bₙ ∩ D = aₙ(Λₙ), and pⁿL lies in Λ for large n. Consequently |Bₙ₊₁|/|Bₙ| is eventually pᵗ even without shifting. For fixed j the finite summand eventually contributes nothing to d(n,j), giving

    limₙ d(n,j) = t − m(j),           t ≤ d(n,j) + m(j) at every n.

The inequality also follows from the label argument on this L. If e is 0 for root number +1 and 1 for −1, [p-parity](https://arxiv.org/pdf/math/0610290#page=2) gives (r+h) mod 2 = e. Thus with u = d(n,j) + b(j) one has r ≤ r+h ≤ u + ((u+e) mod 2). This argument leaves the divisible part of Sha in the estimate.

## An actual rational direction lost at level one

Consider the integral model and two points

    y² + xy = x³ + 11·2²³,      P = (2048,92160),      Q = (3584,212992).

[example.gp](example.gp) checks [PARI's rank interval](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ellrank) [2,2], trivial torsion and Δ = −2²³·11·39862665217. Since c₄ = 1 the model is minimal and the other bad fibers have type I₁. At 2 the split fiber has type I₂₃. The only singular point modulo 2 is (0,0). Q maps to it and has nonzero component, hence generates the component group. The unique i modulo 23 with P+iQ reducing to a smooth point is 14. In units of the component of Q the row is (9,1).

At 23 there are 25 points over the residue field and the reduction is ordinary with trace −1. Multiplication by 25 takes points to the formal subgroup and is a unit on the completion. The formal logarithm there agrees with the parameter −x/y modulo 23². Dividing by 23 and reducing gives the row (1,8) on P,Q. The two rows have determinant −71, a unit. Thus these points form a basis of the rank-two completion by reduction modulo 23.

Here being unramified over Kₙ forces the local class at 23 to be zero. By the [ordinary inertia description](https://static1.squarespace.com/static/57bf2a6de3df281593b7f57d/t/600db4f1676f6519410f71e9/1611511026377/serre_1972_translation.pdf#page=20), the residual representation is triangular with unramified quotient taking Frobenius to −1, and upper diagonal on inertia the surjective mod 23 cyclotomic character. Adjust a Frobenius lift by inertia so both diagonal entries are −1. Its 23rd power gives −I modulo 23, and further 23-powers lift this scalar to each level. On the local field above 23 an unramified character factors through the residue Galois group. Conjugation acts trivially there, so equivariance under −I forces the character to vanish. The inflated class vanishes as well by the central scalar argument.

Normalize the formal row over Zₚ to (1,u) with u ≡ 8 mod p. The rational Kummer subgroup inside Bₙ is therefore given exactly by

    x + uy = 0 mod pⁿ,              9x + y = 0 mod p.

For instance Q−8P passes the first test at n = 1 but fails the second. The solutions are (−upk,pk) with k modulo p^{n−1}, a cyclic group of order p^{n−1}. Thus the rational subgroup contributes no factor of full length n at any n ≥ 1. At the next level it has one factor of length n. The example says nothing about extra characters of B₁ outside this subgroup.

## Verification record

All names are in [Components.lean](Components.lean) under `EllipticRank.Components`. Within a row beginning with `Tower.`, that prefix applies to each name.

| Lean declarations | Checked conclusion and inputs |
| --- | --- |
| `power`, `cocycleSum`, `adjacent` | Iterates and cocycle sum for a congruence endomorphism on an additive group killed by 23ⁿ⁺¹, n ≥ 1 |
| `Tower.next`, `down`, `horizontal`, `bottom`, `cutoff` | Assuming increasing layers and adjacent descent, the two monotonicities and stabilization with finite bottom layer |
| `Tower.sameImage`, `acceptsDown`, `fixedLattice` | Compatible maps and a finite target with safe kernel give simultaneous eventual membership |
| `Tower.lowerLevel`, `finiteReach` | Compatible evaluations and a label killed by 23ʲ give a lift under the stated kernel and initial conditions |
| `jointDifference`, `countLabels`, `lossBound` | Equal labels give differences in the image, then cardinal bounds given injectivity and size hypotheses |
| `rankBound`, `tateValuation`, `blockLength`, `tailJump` | Parity rounding given corank identities, divisibility cancellation and numerical consequences of the cyclic block formula |
| `exampleKernel`, `missedDirection`, `exampleParam`, `examplePeriod` | Residual matrix and witness, integer parameterization for every lifted slope at every positive level and exact period |

The Galois and local arithmetic, Mordell–Weil, the Selmer comparison, parity, the structure theorem applications and the identification of the two rows are outside Lean. The [transcript](verification.log) records the 24 axiom reports. [controls.c](controls.c) checks 559682 matrix columns, the failure at 2, dependent and independent component rows, and all 23 second digits of the example slope. Replacing (9,1) by (3,1) makes the second test redundant. These finite checks do not compute a class group or verify a uniform bound.

Replay with the cached Mathlib revision pinned in [verify.sh](verify.sh), a C11 compiler and PARI/GP.

```sh
set -eo pipefail
sha256sum -c SHA256SUMS
exp build -- env LEAN_NUM_THREADS=4 bash verify.sh /path/to/mathlib4 | diff -u verification.log -
```
