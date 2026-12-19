# An explicit rank cap and an audit of the paired primes

This note checks the [paired-prime proposal](../paired-cusps/README.md) at [its original revision](https://github.com/isogeny-labs/crypto/blob/3d97feb29e5c809c294d2298cc942cc767e0daf3/docs/elliptic-rank-over-q/paired-cusps/README.md). It gives a separate rank calculation that does not need the 3-torsion representation, and revisits the field and sieve arguments. The full arithmetic result remains a paper claim for independent review.

**Proposed strengthening.** For every k ≥ 1 there are infinitely many parameters in the pencil with 2k selected primes for which

    rank E(Q) ≤ 9,
    dim Sel₃(E/Q) with localization zero at 3 ≥ 2k−11,
    dim Sha(E/Q)[3] ≥ 2k−20.

As before, the representation on E[3] is fixed and has image GL₂(F₃). The rank cap of nine concerns a specially chosen sequence of parameters. Nothing here bounds the rank of all curves over Q. The point of the simultaneous estimates is to separate large locally soluble spaces from rational rank even when the 3-torsion representation is fixed.

## 1. A rank inequality without the lifting or sieve arguments

Take **any positive multiple of 9240** as s. In the notation of the pencil write

    H = −3s⁴ + 36s³ + 6s² − 12s + 37,
    L = −3s⁴ − 6s² + 24s + 1,
    a = A/2 = 27s⁶ + 18s⁵ − 135s⁴ + 540s³ + 45s² + 114s − 225.

The models are E : y² = x³ + 2ax² + H³x and its 2-isogenous curve T : y² = x³ − ax² − 7L³x. We scaled the standard dual by x ↦ x/4, y ↦ y/8, preserving the square class of x. The two quadratic discriminants are −112L³ and H³, respectively. We have H,L < 0 and a > 0. Neither H nor L has a prime divisor below 13. They are coprime by the constant Bézout certificate in the original file.

Let P be the primes of odd valuation in L and Q those of odd valuation in H. Write [u/p] for the additive Legendre symbol at an odd prime, equal to 0 on nonzero squares and 1 on nonsquares. Define a binary matrix with rows in P and columns in Q,

    M(p,q) = [q/p] + [−1/p][q/7].

Let ω count distinct prime factors of the absolute value, including primes of even valuation. Then the paper bound is

    rank E(Q) + 2 + 2 rank M ≤ ω(H) + ω(L).                  (1)

The proof uses [descent by a 2-isogeny](https://www.math.ens.psl.eu/~obenoist/refs/Silverman.pdf#page=350). On each model send an ordinary point to the square class of x, the origin to 1, and (0,0) to the coefficient of x. The dimensions of these two images add to rank E(Q)+2. Comparing valuations in the cubic shows that a squarefree representative has prime support only among divisors of the coefficient of x.

### The local conditions

On E the sign is determined at 7. The reduced equation is y² = x(x−1)² since 2a ≡ 5 and H³ ≡ 1. The abscissa class is square at 7, including at the node. In particular −1 is excluded. On T every abscissa class has positive sign, since x < 0 gives x(x²−ax−7L³) < 0. Its odd squarefree representative must be 1 modulo 4. Indeed, for a representative d write x = d(u/v)² in lowest terms. The descent equation for a model with coefficients A₀,B₀ is

    w² = d u⁴ + A₀ u²v² + (B₀/d) v⁴.

Here w is an integer since its square is integral. At 2 on T we have −a ≡ 1 and −7L³ ≡ 1 modulo 4. For d ≡ 3 the right side is 3 modulo 4 whenever u,v are not both even. Thus the exponent of 7 is determined by the other primes of d. The exceptional classes meet both local conditions directly. Similarly the equation on E at 7 becomes d w² = (d u²−v²)² modulo 7, forcing d square for primitive u,v.

At p in P the E-image is locally square. At q in Q the T-image is locally square. Here is a check that also works for **nonsplit** nodes. Let ℓ be the test prime, with B₀ a unit and δ = A₀²−4B₀ of odd positive valuation. If x has nonzero valuation, comparing the extreme terms gives even valuation and square unit part, since B₀ reduces to a square. For a unit x, use

    y²/x = (x+A₀/2)² − δ/4.

The finite valuations on the right cannot tie. The first term must dominate since the left side has even valuation. If the first term vanishes, or if y = 0, the odd valuation of δ rules out the equation. Hence the right side is a square by Hensel lifting, forcing x square. This explains why the test rows use odd valuations. Primes of even valuation still count in the support.

### Why the correction transposes

On E first set the coordinates at even-valuation primes of H to zero. For coordinates z_q on Q, the sign exponent is ∑[q/7]z_q by the condition at 7. The local equations at P are exactly Mz = 0. On T set the analogous coordinates of L to zero. For coordinates t_p on P, the exponent of 7 is ∑[−1/p]t_p by the condition at 2. The equations at Q have entries

    [p/q] + [7/q][−1/p] = [q/p] + [−1/p][q/7].

Quadratic reciprocity contributes [−1/p][−1/q] twice, which cancels in F₂. Thus the second matrix is the transpose. Restoring the omitted coordinates costs at most one dimension each. On E the dimension is at most ω(H)−rank M, and on T it is at most ω(L)−rank M. This gives (1).

For a concrete example choose s = 3420134893458360. Here L = −8317·u and H = −36793·v, with u and v certified prime in [models.gp](models.gp). The two displayed small primes are 1 modulo 84 and mutual quadratic nonresidues. The corresponding matrix entry is 1, so (1) forces rank zero. Direct enumeration also leaves exactly the two torsion classes on each model. This example does **not** certify the auxiliary splitting needed for the 3-Selmer construction.

## 2. Prime selection and global lifting

Use the fixed V and K = Q(V) of the [original note](../paired-cusps/README.md). Take S₀ to consist of infinity and the five primes ≤ 11. Enlarge the fixed splitting field to include the two quartics and μ₈₄. Its ramification is still inside S₀. At each step require the new prime to split there, so the selected primes are 1 modulo 84.

The following check realizes the prescribed Legendre signs without assuming any statistical independence. At each previous prime p, inertia fixes the entire fixed field. It has an element acting by −1 on √p and trivially on every other earlier square root. The fields cutting out earlier V-valued classes and the dual classes have elementary abelian 3-group over K, since the coefficients are trivial over K. The same exponent-three assertion holds for the normal closure of the cube roots used by the ray construction, since K contains μ₃. Thus the cube of that inertia element fixes every required splitting field and keeps its sign on √p. Take a product of these cubes to specify any desired signs. Apply [Chebotarev](https://math.mit.edu/classes/18.785/2021fa/LectureNotes28.pdf#page=6) in the finite compositum. Conjugation preserves all these restrictions. Choose cross signs so that [qⱼ/pᵢ] is the identity matrix. As the selected primes are 1 modulo 4, this is also a submatrix of M. Its rank is k.

We checked the lifting step against the following possible failures.

* **The moving dual group.** Before choosing the next prime, take S = S₀ together with the previous primes. For the smaller structure, zero on S and unramified elsewhere, the dual is unrestricted at S and unramified elsewhere. Its finite global group can therefore be included among the splitting requirements before choosing the new prime. Local triviality there gives surjectivity onto the tame inertia quotient by [Poitou–Tate duality](https://swc-math.github.io/notes/files/99RubinES.pdf#page=27). Earlier classes are themselves unramified outside S, so the same choice ensures their new localization is zero.
* **Losing a ray functional.** An injection of residue units into a ray class group need not remain injective modulo cubes. For the alternative construction one must invert S and adjoin cube roots both of S-units and of generators of cubes of representatives of S-class group 3-torsion. The ideal calculation in §2 of the original note then puts any residue mapping to a cube in the cube subgroup already. The residue units have a nonzero cubic quotient because the prime splits in K. Only one prime of K contributes to inertia in the transfer. No division by the degree of K is used.
* **Choice of the Tate line.** Select the lifts of a basis of V before specializing s. After specialization take their linear combination giving the required nonzero inertia value. It vanishes at all other selected primes. Its self-cup has a single possible nonzero local invariant, so global reciprocity forces the Frobenius vector onto the same line as inertia. Vanishing at the other primes is essential here. The [original Lean file](../paired-cusps/Paired.lean) checks the determinant calculation and the transfer identities.

These checks did not reveal an incompatibility. They do not formalize the global duality theorems or construct the number fields in Lean.

## 3. Making the sieve constant explicit

Impose s ≡ 0 modulo 9240 = 8·3·5·7·11 and the chosen simple-root congruences at the selected primes. At pᵢ make L have valuation one and at qᵢ make H have valuation one. Use a progression s = s₀ + Wn where W = 9240·∏(pᵢqᵢ)². Write

    F(n) = (−L(s)/∏pᵢ) · (−H(s)/∏qᵢ).

This is a polynomial in Z[n]. Constant terms are integral by the choice of s₀ and all nonconstant terms before division contain W. Check its sieve parameters directly.

* H and L are irreducible over Q by reduction modulo 5. After multiplying by 3 their reductions are monic with no linear or monic quadratic factor. The affine substitution and division by constants preserve irreducibility over Q and the two factors are distinct. The degree is 8 and the number of irreducible factors is 2.
* A selected prime never divides F because the prescribed valuation is exactly one. A prime below 13 never divides F since s is zero there and H(0)L(0) = 37. At any other prime the leading coefficient is a unit and there are at most eight roots. Thus F has no fixed prime divisor. In particular both integral factors are primitive.

We use **the weighted-sieve estimate for Σ₁** in [Booker and Browning, §3, equation (6)](https://arxiv.org/pdf/1511.00601#page=5), with the [supplementary table, h = 8 and κ = 2](https://arxiv.org/src/1511.00601v2/anc/dhr.html). This distinction matters. Theorem 1.1 of the paper is a square-free result restricted to factors of degree at most three. The large-square estimate for Σ₂ needs that restriction. We only require a bound on the number of prime factors counted with multiplicity, and use no square-free conclusion. The root counts in §2 and the application of the weighted sieve in §3 work for the two distinct quartics. The finite set of bad primes and the implied constants can depend on the chosen progression. The quantifier is infinitely many n for each fixed k.

The published program with κ = 2 gives R ≈ 11.9238276 for degree eight and the admissible count r = 11. The [replay](dhr.log) used the authors' unchanged C source with FLINT 3.4.0. This reproduces their computation. An independent implementation of the interval arithmetic is outside this audit. Taking the weighted-sieve result as an input gives infinitely many n with Ω(F(n)) ≤ 11.

For those n the combined number of distinct prime factors is at most 2k+11. The selected k by k submatrix has rank k. Substituting in (1) yields **rank E(Q) ≤ 9**. More generally, with t distinct additional prime factors the cap is t−2.

## 4. Cost of remaining local tests

The original construction gives 2k independent classes before imposing conditions at additional primes. At a remaining prime ℓ outside S₀ of bad reduction the curve is multiplicative. Indeed ℓ divides exactly one of H,L and c₄ is a unit. Every class in the span is unramified there. For split reduction compose with the Tate projection E[3] → Z/3. The resulting unramified scalar character is determined by one Frobenius value. If it vanishes, exactness gives a lift to H¹(Q_ℓ,μ₃). Such classes are Kummer since a representative in Q_ℓ× gives a point under Tate uniformization. This implication does not require the unit part of the Tate parameter to be a cube.

In the nonsplit case make the same test after the [unramified quadratic extension](https://arxiv.org/pdf/1912.12928#page=10). Local Kummer membership descends since the image in H¹(Q_ℓ,E)[3] is killed by restriction and hence by two via corestriction. Thus in both cases one scalar condition suffices. At a good prime outside S₀ no condition is needed, and the classes are already zero on S₀. Intersecting these kernels loses at most t dimensions. Consequently

    dim Sel₃ with zero localization at 3 ≥ 2k−t,
    dim Sha[3] ≥ 2k−2t+2,

using E(Q)[3] = 0 and [Kummer exactness](https://www.math.ens.psl.eu/~obenoist/refs/Silverman.pdf#page=340). With t ≤ 11 this gives the proposed bounds. The projected Frobenius test of [the cubic row construction](../cubic-row/README.md) still accepts the resulting Selmer classes. Its failure to separate these classes from rational points is the reason a separate descent is useful here.

## 5. Scope of verification

The [Lean source](Audit.lean) is separate from the original proof file. All declarations below are in `EllipticRank.Audit`. The [audit log](verification.log) has 28 theorem reports.

| Declarations | Checked implications |
| --- | --- |
| `scaledDual`, `largeSigns` | Dual coefficient identity and signs for s ≥ 16 |
| `Hmod5`, `Lmod5`, `noLinear`, `noQuadratics` | Normalized reductions and the finite root and coefficient exclusions |
| `noSmallRoots`, `avoidRoot`, `dividedValue` | Small-prime exclusions, invertible affine change over a prime field and divisibility after removing an exact factor |
| `cubeSigns` | Products of cubed inertia elements realize every pattern given the individual signs and exponent-three restriction |
| `minusOneAtSeven`, `sevenAtTwo`, `dualUnitTest`, `sourceAtSeven`, `positiveDual` | Local quartic exclusions, square detection over a field and positivity of nonzero rational abscissas under the equation |
| `correctedTranspose`, `rawFails`, `oddNodeOrders` | Reciprocity correction given two reciprocity identities, a control for mismatched bits and the valuation comparison |
| `supportBound`, `rectangular`, `matrixBound`, `twoDirections`, `twoExtra` | Rank inequalities given the local support and dimension hypotheses |
| `singleTest`, `combinedTests`, `explicitCap`, `shaEstimate`, `unboundedAtNine` | Linear costs and estimates given the numerical inputs, including the family and sieve hypotheses |

No Lean declaration here computes a Selmer group, a ray class field or a sieve bound for polynomial values. The arithmetic identification of the local equations and the external comparisons remain paper arguments. The example certifies the two extra primes and tests the descent calculation. It does not give a rank-zero sequence with increasing Sha.

[controls.c](controls.c) uses polynomial division, direct square enumeration and sign patterns. It changes the coefficients at both local tests and replaces the cube by a square. [models.gp](models.gp) drops each small-place test in turn. Across the first 60 positive multiples of 9240 it checks transposition and the two torsion vectors. The raw Legendre entries disagree on 132 of 536 pairs. These are finite controls, with no sampling interpretation.

### Replay

Use the same cached Mathlib checkout as the [previous note](../paired-cusps/verify.sh). The published sieve program is an optional separate replay with a pinned source hash. Its source is not redistributed here.

```sh
set -eo pipefail
sha256sum -c SHA256SUMS
exp build -- env LEAN_NUM_THREADS=4 bash verify.sh /path/to/mathlib4 | diff -u verification.log -
tmp=$(mktemp -d)
curl -fsSL https://arxiv.org/src/1511.00601v2/anc/dhr.c -o "$tmp/dhr.c"
exp compute -- bash verify-dhr.sh "$tmp/dhr.c" | diff -u dhr.log -
```
