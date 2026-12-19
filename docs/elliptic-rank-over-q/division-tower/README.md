# Rational rank and the last multiplication image in division fields

Let E/Q be arbitrary, p = 23, Mₙ = E[pⁿ], Kₙ = Q(Mₙ), Gₙ = Gal(Kₙ/Q). Use the ordinary ideal class group, and count **equivariant homomorphisms** over the fixed base Q. For n ≥ 1 set

    Bₙ = Hom_{Gₙ}(Cl(Kₙ), Mₙ),
    Cₙ = Bₙ₊c[pⁿ] = Hom_{Gₙ₊c}(Cl(Kₙ₊c), Mₙ),
    p^{uₙ} = |p^{n−1} Cₙ|.

The fixed shift c ≥ 0 can depend on the model. Choose it so that pᶜ kills E(Qᵥ)[p∞] at p and every bad finite place. For instance take the maximum p-adic valuation of the products of the Tamagawa number with the nonsingular reduction group order on a minimal model there. The formal kernel is pro-v away from p and torsion-free over pZₚ at p by the formal logarithm. No global point search is involved.

Thus uₙ counts the cyclic factors of Cₙ of order exactly pⁿ. Equivalently it counts factors of Bₙ₊c of order at least pⁿ. Shorter factors are ignored. Define r = rank E(Q), h = corank of Sha(E/Q)[p∞], and e = 0 for root number +1 or 1 for −1. The corank h counts copies of Qₚ/Zₚ in the divisible part.

**Paper claim, with partial Lean verification.** There is an integer t ≥ 0 such that

    uₙ ≥ t at every level,                   uₙ = t eventually,
    |Cₙ₊₁| = pᵗ |Cₙ| eventually,             r + h = t + ((t+e) mod 2).

In particular a single level gives the unconditional-in-Sha upper test

    r ≤ r+h ≤ uₙ + ((uₙ+e) mod 2).

If r > 0 then t = r−1+h. If h = 0 then t = max(r−1,0), including rank zero. The argument does not assume h = 0. It separates off every finite contribution from Sha. Divisible Sha remains a possible contribution. A few equal values of uₙ do not certify stabilization.

For a **uniform** application it would suffice to find one absolute B such that for every curve some n, allowed to depend on the curve, has uₙ ≤ B. This would give r ≤ B+1. Such a bound is equivalent to uniform boundedness of r+h up to a shift of one in the constants. It could be stronger than bounding r alone. **No uniform estimate is established here.**

### Relation to other results

[Hiranouchi and Ohshita, Theorems 1.1 and 5.16](https://arxiv.org/pdf/2203.16039#page=2) compare class groups and fine Selmer groups over varying cyclotomic layers under specific hypotheses. [Dainobu](https://arxiv.org/pdf/2405.19142#page=3) studies the p-division field and p-adic L-functions. Here we use full Gₙ-equivariance over Q, with no cyclotomic base change, and aim for an eventual exact ratio and a one-level upper bound at every E/Q, including bad reduction at p. We give the argument below for review without claiming priority. The [single radical construction](https://github.com/isogeny-labs/crypto/blob/9cef1cfa3a73909232bd8828aab9ea9f0687e038/docs/elliptic-rank-over-q/unramified-rank/README.md) at level one used a different field and retained local corrections for arbitrarily many bad primes. Here Kₙ has no extra radical. All bounded errors may depend on E.

## 1. A common ambient group

Write A = E[p∞] and H = H¹(Q,A), with continuous Galois cohomology and discrete coefficients. We explain why Cₙ embeds canonically in H and the subgroups increase.

[Mazur's isogeny theorem](https://arxiv.org/pdf/2209.03153#page=1) implies irreducibility of M₁. In particular A(Q) = 0, so H¹(Q,Mₙ) identifies with H[pⁿ] by the multiplication sequence. We need a scalar in G₁ different from 1. Here are details for p = 23.

* If 23 divides |G₁|, an element of order 23 is a transvection. A conjugate has a different fixed line by irreducibility. In a basis along the two lines, their powers supply all elementary upper and lower unipotents. These generate SL₂, so −I is available.
* Otherwise suppose −I is absent. The determinant is onto by the Weil pairing. Its kernel J has odd order since the only involution of SL₂ is −I. Thus |J| divides 33, the odd part of 23²−1. J is cyclic by Sylow theory, including in order 33. If J is trivial, the whole group is cyclic and commutes with complex conjugation, contradicting irreducibility because complex conjugation has two distinct rational eigenlines on M₁. Otherwise a generator of J is semisimple and nonscalar. Its two eigenlines over the algebraic closure are permuted by G₁. If the permutation action is trivial the group is abelian, again impossible. The subgroup fixing both lines has index two, hence contains a diagonal element g with determinant different from 1. Multiplication by its conjugate under an element exchanging the lines gives det(g)·I.

This scalar lifts to a scalar a in Gₙ with 1−a a unit. Indeed write any matrix lift as an integer unit times I+pB modulo pⁿ. Raising it to p^{n−1} kills the second factor and leaves the residue of the unit unchanged.

Apply this at level n+c, acting on Mₙ. Let N be the absolute Galois group of Kₙ₊c and z a lift of a to the absolute group of Q. For an equivariant additive character φ of N with values in Mₙ the cocycle

    g ↦ (1−a)⁻¹ φ(g z g⁻¹ z⁻¹)

restricts to φ, by the commutator identity. Comparing c(gz) and c(zg) shows that a cocycle zero on N is a coboundary. These formulas are checked over general commutative coefficient rings in [Growth.lean](Growth.lean). Thus restriction is an isomorphism onto equivariant characters. By [unramified class field theory](https://math.mit.edu/classes/18.785/2021fa/LectureNotes28.pdf), Cₙ corresponds exactly to the classes unramified over Kₙ₊c. The fields contain μₚ and have no real places. Restricting an unramified character further preserves this condition. With the coefficient inclusions Mₙ ⊂ Mₙ₊₁ this gives Cₙ ⊆ Cₙ₊₁ inside H. Put C₀ = 0 and X = ⋃ Cₙ.

## 2. Comparing X with the strict local kernel

Define R as the kernel of H → ∏ᵥ H¹(Qᵥ,A), and D as its maximal divisible subgroup. The [Kummer sequence and Selmer definitions](https://www.math.ens.psl.eu/~obenoist/refs/Silverman.pdf#page=340) give

    0 → E(Q) ⊗ Qₚ/Zₚ → Sel_{p∞}(E/Q) → Sha(E/Q)[p∞] → 0.

The middle group has finite p-torsion by finite descent, so is a sum of finitely many copies of Qₚ/Zₚ and a finite group. At v ≠ p the local Kummer image in H¹(Qᵥ,A) is zero since the corresponding tensor product vanishes. At p it is Qₚ/Zₚ by the open formal subgroup in E(Qₚ). Thus R is the kernel of localization of the ordinary Selmer group at p. With δ the corank of its image,

    t = corank R = r+h−δ,        δ ∈ {0,1},        |D[p]| = pᵗ.

If r > 0 a non-torsion rational point stays non-torsion in E(Qₚ). Its nonzero projection to the free Zₚ direction induces a surjection on Qₚ/Zₚ, so δ = 1. By [Dokchitser and Dokchitser, Theorem 1.4](https://arxiv.org/pdf/math/0610290#page=2), r+h has parity e. This yields the rounding rule in the claim.

### Inclusion of D at every level

For y in R[pⁿ], its lift to H¹(Q,Mₙ) restricts at every place to a cocycle σ ↦ σb−b for a local primitive b in A. Hence pⁿb is fixed locally. At p and bad primes, pᶜ kills pⁿb by construction. Thus b lies in Mₙ₊c and the restriction over Kₙ₊c is zero there. Elsewhere inertia acts trivially on all of A by good reduction, and the real place causes no problem for odd p. This gives R[pⁿ] ⊆ Cₙ, in particular D[pⁿ] ⊆ Cₙ.

**Why the shift is there.** An initial attempt used Kₙ alone. Moving down from coefficients at n+c via pᶜ does not kill the boundary. The new primitive pᶜb has pⁿ multiple equal to pⁿ⁺ᶜb, the original fixed torsion point. Instead enlarge the field and keep the coefficients. The [native check](controls.c) exhibits the issue on torsion modules. It makes no claim that every curve needs this shift.

### The other inclusion up to finite index

At a good prime away from p, Kₙ₊c is unramified, so classes of X are unramified over Qᵥ. Their images in H¹(Qᵥ,A) vanish since Frobenius minus identity is surjective on A. Its kernel is finite because the finite-field point group is finite. At the finitely many bad primes away from p the full H¹(Qᵥ,A) is finite by local Tate duality and Kummer, since E(Qᵥ) has finite p-primary quotient there. We handle p below. Together these give finiteness of X/R. Hence X/D is finite since R/D is finite.

## 3. Local restriction at p for every reduction type

Let F = Qₚ, F∞ = F(A) and J = Gal(F∞/F). The restriction of any class in X to the absolute group of F∞ is unramified. It is an additive character, equivariant under J. Its values lie in A(F), since the unramified quotient is procyclic and conjugation acts trivially there. There are only finitely many such characters. By inflation-restriction it remains to check finiteness of H¹(J,A).

The following argument uses the standard local structure of elliptic curves, including [semistable reduction](https://www.math.ens.psl.eu/~obenoist/refs/Silverman.pdf#page=217), the [formal group height criterion](https://www.math.ens.psl.eu/~obenoist/refs/Silverman.pdf#page=162) and [Tate uniformization](https://www.math.ens.psl.eu/~obenoist/refs/Silverman.pdf#page=455). We may replace F by a finite extension, or J by an open subgroup. Indeed restriction has kernel killed by the index by corestriction. Each fixed-exponent subgroup of H¹(J,A) is finite, by inflation into H¹(F,A) and finiteness of local cohomology of the finite modules Mₙ. A scalar λI ≠ I in J suffices, since comparing a cocycle on commuting products shows λ−1 annihilates its cohomology class.

### Good ordinary

Reduction on the Tate module gives an unramified rank-one quotient on which Frobenius acts by the unit root α. The kernel is rank one with character cyclotomic times the inverse of the quotient character, by determinant. Indeed the geometric special fiber has pⁿ points of pⁿ-torsion, lifting by finite flatness over the strict local base after allowing algebraic extensions. Frobenius on this étale part satisfies its quadratic polynomial. The unit root has infinite order by the Weil absolute values. Inertia has open cyclotomic image. Hence the diagonal pairs occurring in the triangular representation form an open subgroup of (Zₚ*)².

Choose an element with both diagonal entries the same infinite-order unit. If the group has no nontrivial unipotent in the diagonal kernel, it is abelian. Commuting with an element with distinct diagonal entries makes our chosen element scalar. Otherwise the unipotent kernel is open in the additive upper right coordinate. After taking a high p-power of the chosen element its off-diagonal part can be cancelled by that kernel. The resulting scalar is nonidentity.

### Good supersingular

For clarity here is a matrix argument that also works over a ramified finite extension F. A compatible sequence of primitive division points Pₙ reduces to the origin. Write vₙ for the normalized valuation of its formal parameter, using v(F*) = Z. These valuations decrease to zero. In fact multiplication by p has linear coefficient p and integral higher coefficients, so vₙ₋₁ ≥ min(v(p)+vₙ, 2vₙ). Height two makes the degree-p² term the first with unit coefficient. For vₙ sufficiently small it strictly dominates all other terms. Thus vₙ₋₁ = p²vₙ eventually. The denominators in lowest terms grow as a positive constant times p²ⁿ. Consequently [F(Pₙ):F] is at least a positive constant times p²ⁿ, by the ramification index. This argument works for any primitive sequence and survives finite extension. No open subgroup can preserve a Qₚ-line, since a primitive vector along that line would have orbit of size at most pⁿ at level n.

Let U be the intersection of J with I+p Mat₂(Zₚ) and L the Qₚ-span of log U. We use the convergent matrix logarithm and exponential for odd p, as in [p-adic Lie theory](https://www.math.u-bordeaux.fr/~jquint/publications/padicliegroup.pdf). L is stable under conjugation by U. Differentiating conjugation by exp(tX), X in log U and t in Zₚ, gives closure under brackets. These powers lie in U by closure and density of integer exponents. A neighborhood of zero in L belongs to log U. Indeed for a basis Xᵢ from log U the map

    (tᵢ) ↦ log(∏ exp(tᵢ Xᵢ))

takes small arguments into L and has invertible derivative. In basis coordinates, on a small ball the nonlinear part is strictly contracting, which gives local surjectivity by iteration. The determinant has open image by the Weil pairing, so L contains a matrix of nonzero trace. Also dim L ≥ 2, since a one-dimensional bounded logarithm lattice has only O(pⁿ) residues modulo pⁿ, and exponentiation preserves congruences on p Mat₂. That would contradict the orbit bound.

Suppose L contains no nonzero scalar. Projection onto traceless matrices by subtracting half the trace is then an injective Lie map. A three-dimensional image would be all of sl₂. This is perfect, so the same would hold for L, contradicting nonzero trace. A two-dimensional image is nonabelian since the centralizer of any nonzero element inside sl₂ has dimension one. Its derived algebra is a line spanned by Z ≠ 0, with [Y,Z] = λZ for some λ ≠ 0. Taking the trace after multiplying by Z gives tr(Z²) = 0. Thus Z is nilpotent. Conjugation by U preserves the derived line and hence the rational kernel line of Z, again impossible. Thus L contains a nonzero scalar, and local surjectivity above supplies a nonidentity scalar in U.

### Split multiplicative

The Tate parameter q has positive valuation. In a Tate basis the matrices have bottom row (0,1), with cyclotomic upper left entry. The unipotent subgroup is open in the upper right coordinate. Otherwise it would be zero since it is a closed subgroup of Zₚ. In that case the Kummer cocycle of q with coefficients Zₚ(1) factors through the cyclotomic image. Commutation with an element acting by a unit different from 1 would kill this class by a nonzero scalar. This is impossible since valuation sends its reductions to v(q) modulo pⁿ for all n.

The image thus contains an open subgroup generated topologically by U with diagonal entries 1 and upper right u = pⁱ, and S = diag(a,1) with a = 1+pʲ for sufficiently large i,j. Indeed the projection onto the upper left units is open and the subgroup has finite index in the full triangular group with bottom row (0,1). Normalize a cocycle by subtracting a coboundary to give c(U) = (0,b), c(S) = (0,d). This uses divisibility of Qₚ/Zₚ and the independent shifts u times the second coordinate and (a−1) times the first. The relation SU = UᵃS gives

    (a−1)b = 0,           binom(a,2) u b + a u d = 0.

Thus 2au d = 0. There are only finitely many normalized pairs, and their values on the generators determine a continuous cocycle. This finishes local finiteness at p.

## 4. Why the counts stabilize

Choose a finite set of representatives for X/D. As Cₙ increases, some C_N contains them all. For every n ≥ N,

    Cₙ = X[pⁿ].

Indeed an element killed by pⁿ differs from its representative by an element of D[pⁿ], which is already in Cₙ. This is the point where uniform control of the local shift is used for a fixed E. It gives no effective N.

For all n ≥ 1, pⁿ⁻¹ Cₙ contains D[p] by divisibility and D[pⁿ] ⊆ Cₙ. For n > N the representatives in C_N are killed by pⁿ⁻¹, so there is equality. Multiplication by pⁿ on Cₙ₊₁ then has image D[p] and kernel Cₙ for n ≥ N. This gives the exact ratio. In fact the count of factors reaching the cutoff has minimum t, attained at every sufficiently large level, even if early counts vary irregularly. Rounding t up to parity e is monotone. This gives the single-level upper test and the stated eventual formulas.

## Verification boundary

[Growth.lean](Growth.lean) uses namespace `EllipticRank.Growth`. Its structure `Layers` requires finite increasing layers killed by pⁿ, divisibility of D, inclusion of D[pⁿ] at each level and a finite cover modulo D. The arithmetic construction of these data is outside Lean.

| Lean declarations | Checked consequences and inputs |
| --- | --- |
| `delta_mul`, `extend`, `centralKill` | Commutator identity, extension of equivariant characters and uniqueness modulo coboundaries given a central scalar with 1−a invertible over the coefficient ring |
| `localShift`, `unchangedBoundary` | Fixing the shifted torsion fixes a local primitive. Lowering coefficients alone can preserve the boundary input. |
| `powerRule`, `tateBounds` | Unipotent power recurrence and normalized torsion bounds given both coordinates of the Tate relation |
| `Layers.lift`, `representatives`, `eventual`, `saturated`, `topImage` | Divisible lifts, eventual representatives, equality with killed subgroups and control of the last multiplication image |
| `Layers.step`, `growth`, `unique`, `threshold` | Explicit fiber bijection, eventual cardinal ratio, uniqueness on a cofinal subsequence and a ratio threshold |
| `Layers.recover`, `slope` | Given the arithmetic corank, localization and parity inputs as applicable, distinguish the rank from the divisible contribution |
| `Layers.allLevels`, `topBound`, `topExact`, `finiteCriterion`, `finiteUpper` | One-sided test at all levels, eventual equality, minimum criterion and the parity-corrected upper bound |

Within the table, names after the first in each `Layers` row have that same prefix. The [axiom transcript](verification.log) lists every full name. The Galois image, class field, cohomology, reduction, local analytic and parity arguments are not formalized end to end.

[controls.c](controls.c) enumerates truncated divisible and finite coordinates with a change of coordinates. It tests late entry and the upper test, and counts jumps after equal normalized counts. It also checks normalized Tate pairs at moduli 23² and 23³, including the false positives from dropping the horizontal relation. For the shift control an automorphism multiplying by 1+23ⁿ fixes the subgroup killed by 23ⁿ in a cyclic group of order 23ⁿ⁺¹, but moves its generator. These are abstract module examples. They need not arise from the tested curves.

[reduction.gp](reduction.gp) checks y² = x³−3x+B for B = 0, 1, 25 at 23. PARI reduction data are compared with Hasse invariant calculations for the first two models and with the Tate valuation and a nonsplit twist for the third. This checks the three branches on small inputs. Neither program evaluates a division-field class group or certifies an actual stabilization level.

### Replay

Use the cached Mathlib checkout pinned in [verify.sh](verify.sh), a C11 compiler and PARI/GP. From this directory run

```sh
set -eo pipefail
sha256sum -c SHA256SUMS
exp build -- env LEAN_NUM_THREADS=4 bash verify.sh /path/to/mathlib4 | diff -u verification.log -
```
