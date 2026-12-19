# Fixed 3-torsion and bounded rational rank in a Hesse pencil

## Claim for independent review

The following is a paper argument with partial Lean verification. The arithmetic construction is unverified. No priority claim is intended.

Put E₀ : y² = x³ + x − 2 and V = E₀[3] over an algebraic closure of Q. The proposed conclusion is that **one constant b** works as follows. For every k ≥ 1 there is an E/Q with a rational point of order two and E[3] ≅ V as Galois modules, satisfying

    rank E(Q) ≤ 2b,
    dim Sel₃(E/Q) with zero localization at 3 ≥ 2k − 2b,
    dim Sha(E/Q)[3] ≥ 2k − 4b.

All dimensions in these inequalities except rank are over F₃. The image on V is GL₂(F₃), so there is no rational 3-isogeny. Neither finiteness of Sha nor any rank conjecture is assumed.

There is a consequence for the [degree-24 test and its Frobenius equations](https://github.com/isogeny-labs/crypto/blob/9b3b258e931eaffef71cc80462e9c0eb7df4f84f/docs/elliptic-rank-over-q/cubic-row/README.md). In the notation of that argument, dim ker P ≥ 2k−2b even though the ranks stay bounded. The classes used below satisfy the full local 3-Selmer conditions. Additional necessary tests shared by all such classes cannot exclude them. This addresses the test on the class of full-image curves with selected primes. It makes no assertion about the narrower CRT subfamily used as an example there, or about the ranks being zero.

**Uniform boundedness of rank over all E/Q remains open.** The 2-descent cap below depends on arranging a specific pattern of quadratic residues. It supplies no such cap for arbitrary curves.

## 1. Two kinds of bad prime with fixed 3-torsion

The base discriminant is −1792. The 3-division quartic 3x⁴ + 6x² − 24x − 1 is irreducible modulo 5, hence over Q (also checked by PARI). Its roots correspond to the four lines of V. At 7 the minimal discriminant has valuation one and c₄ is a unit. Tate uniformization after at most an unramified quadratic extension supplies a transvection on V. A conjugate has a different fixed line by irreducibility. Their powers give the upper and lower elementary matrices in a basis on these lines. Together with surjectivity of the determinant from the Weil pairing this gives GL₂(F₃). Write K = Q(V).

Use the following polynomials.

    D = s³+s−2
    N = 1−3s²+18s
    L = −3s⁴−6s²+24s+1
    H = −3s⁴+36s³+6s²−12s+37
    A = 54s⁶+36s⁵−270s⁴+1080s³+90s²+228s−450
    Eₛ : Y² = X³ + A X² + H³ X
    C = A²−4H³ = −112 L³
    Δ(Eₛ) = −1792 H⁶ L³.

For any integer s with LH ≠ 0 this is a member of the Hesse pencil of E₀. Indeed take the cubic

    (N−3D x)y² = N(x³+x−2) + D(3x²−18x−1).

The second cubic in this linear combination is the Hessian up to a nonzero scalar. The right side vanishes at x = s. Put z = (x−s)/(N−3D x). Substitution x = (s+Nz)/(1+3Dz) gives

    ((1+3Dz)y)² = z(H+Az+H²z²).

Thus X = H²z and Y = H²(1+3Dz)y. In projective coordinates the map is [H²(x−sw) : H²Ly : Nw−3Dx]. It is invertible since N−3Ds = L ≠ 0 and preserves the origin [0:1:0]. The [Hesse pencil theorem of Anema, Top and Tuijp](https://www.math.rug.nl/~top/HessePencil.pdf#page=2) identifies the 3-torsion including its pairing.

Outside 2, 3, 7 the two quartics have simple, disjoint roots by the three Bézout identities in [Paired.lean](Paired.lean). At a prime dividing one quartic exactly once, c₄ = 16(A²−3H³) is a unit. We will use primes splitting completely in K, all ≡ 1 modulo 12. At these primes the multiplicative reduction must split. Otherwise the unramified quadratic twist in the Tate representation gives Frobenius eigenvalues −1 modulo three, incompatible with trivial local 3-torsion action. For the 2-isogenous curve E′ : Y² = X³ − 2A X² + C X the roles reverse, since (−2A)²−4C = 16H³.

| Prime | Condition | E | E′ | Forced local square classes |
| --- | --- | --- | --- | --- |
| pᵢ | ordₚ L = 1 | split I₃ | split I₆ | abscissas on E |
| qᵢ | ord_q H = 1 | split I₆ | split I₃ | abscissas on E′ |

At either kind of prime the Tate parameter is a local cube because the entire 3-torsion is rational. In a Tate basis the μ₃-line will be called the Tate line. It may vary from prime to prime. We will have a choice of classes in **every** direction before choosing s.

## 2. Selecting primes and constructing classes

Fix S₀ containing the real place and the primes ≤ 11. There will be 2k distinct primes p₁,q₁,…,pₖ,qₖ outside S₀. In addition to the splitting conditions require

    (qⱼ/pᵢ) = (pᵢ/qⱼ) = −1 if i = j, and +1 otherwise.

Here the parentheses are Legendre symbols. At each selected prime v we want classes in H¹(Q,V) with arbitrary specified value on a generator of tame 3-inertia there, unramified outside v, zero locally at S₀ and at all other selected primes. We use two constructions of the required lifting step. Either one suffices.

### Via Poitou–Tate

When choosing v, let S be S₀ together with all earlier selected primes. Split v in K and in the finite extensions cutting out the classes in H¹(G_{Q,S},V) after restriction to K. This group consists of classes unramified outside S and is finite by Hermite–Minkowski, using the bounded-degree representations into V ⋊ GL₂(F₃). Over K the classes are homomorphisms into V. The compositum is Galois over Q, with 3-group over K. Every such class has zero localization at v.

Compare two Selmer structures on V, both zero on S and unramified elsewhere except possibly at v. At v the smaller condition is unramified and the larger condition is all of H¹. The dual of the smaller structure is unrestricted at S and unramified elsewhere, by the Weil pairing and local duality. Its global group is exactly the one just killed at v. By [Poitou–Tate orthogonality for nested conditions](https://swc-math.github.io/notes/files/99RubinES.pdf#page=27) (also Mazur–Rubin, Kolyvagin Systems, Theorem 2.3.4), the image of the larger group in H¹(Q_v,V)/H¹_unr is the whole quotient. This quotient identifies with V by tame inertia since v ≡ 1 modulo three and the local action is trivial. In choosing each later prime the classes already constructed belong to the enlarged group unramified outside S. Thus they vanish at every later prime too.

### Via a ray class character

Here is a separate route to the lifting step. On K invert the finite places above S. Choose representatives J of the 3-torsion of the resulting S-class group, with J³ = (α_J) as S-ideals. Adjoin to K the cube roots of these α_J, of generators of the S-unit group, and of all their conjugates. This again gives a 3-extension over K since μ₃ ⊂ K. Have v split there and avoid all supports. Also split v in the fields over K of the earlier classes. Fix one place w above v.

In the [ray class sequence](https://math.mit.edu/classes/18.785/2021fa/LectureNotes21.pdf#page=5) for modulus w with the primes over S split, the residue units modulo cubes inject into the ray class group modulo cubes. To see this let (a) represent a residue class that becomes a cube, with a a unit at w. If (a) equals J′³ in the ray class group, the S-class of J′ is killed by three. Write J′ = J(t) in S-ideals. Then a differs from α_J t³ by an S-unit and an element congruent to 1 at w. Thus the residue of a is a cube by the chosen splitting. This argument accounts for the possible obstruction from ordinary ideal classes, even when S-units alone would give an incomplete test.

Take a linear functional nonzero on that residue line. By global class field theory it gives a cubic character ψ of K ramified at w, unramified away from w and zero above S. Normalize its inertia value to one. For u in V, corestrict ψ·u to Q. Locally at v this is a sum over the places above v, exactly one of which contributes on inertia. Choosing the embedding for w as the identity gives value u. There is no averaging by [K:Q], which is divisible by three.

Explicitly, on the absolute group choose representatives tᵢ for i in Gal(K/Q). With gi denoting the induced permutation, put

    a(g,i) = ψ(t_{gi}⁻¹ g tᵢ),     wᵢ = i·u,     c(g) = ∑ᵢ a(g,i) w_{gi}.

The product rule is a(gh,i) = a(g,hi)+a(h,i). Changing representatives changes c by a coboundary. On any decomposition group over S choose representatives separately in each orbit by translating a base representative with local elements. Each argument of ψ then lies in a local subgroup where ψ is zero. Elsewhere away from v and S, inertia fixes K and every summand on inertia vanishes. This checks the local assertions without using the Poitou–Tate conclusion.

### Compatibility with the Legendre symbols

At every step include the fixed splitting fields of H, L, μ₄ and K. They are unramified at all earlier primes by the Bézout identities and good reduction, with the small primes in S₀. Over those fixed fields the additional splitting requirements above give a 3-extension. Therefore any quadratic subfield of the required splitting field lies in the fixed part. Every nontrivial product of earlier prime square classes gives a quadratic field ramified at some earlier prime. Thus the multiquadratic extension generated by their square roots intersects the splitting field trivially. By [Chebotarev](https://math.mit.edu/classes/18.785/2021fa/LectureNotes28.pdf#page=6) we can require identity on the splitting field and any prescribed signs on the earlier roots. Quadratic reciprocity gives the same signs in the other direction. This is a finite induction for each k.

## 3. A bound on the number of remaining bad primes

At pᵢ choose a root of L and at qᵢ a root of H. They exist by splitting. At each prime avoid the unique lift modulo its square at which the corresponding valuation would exceed one. The Chinese remainder theorem gives s = s₀ + M n with M the product of the squares of the 2k primes. The coefficients of the degree-eight polynomial f(n) = L(s)H(s) depend on this progression.

Here is why the cost in **other distinct primes** is bounded independently of k. For primes ℓ outside S₀ and M the number ρ(ℓ) of roots of f is at most eight, since M is invertible there. Set ρ(ℓ) = 0 at the omitted primes. For squarefree d supported on the sieving primes the count up to X is Xρ(d)/d + O(ρ(d)), by CRT. The density g(ℓ) = ρ(ℓ)/ℓ satisfies a dimension-eight upper sieve condition with absolute constants. Indeed the product of (1−g(ℓ))⁻¹ over w ≤ ℓ < z is at most

    (log z / log w)⁸ (1 + O(1/log w))

by Mertens' product theorem and the summable quadratic terms. Omitted primes only decrease the product. At level X^{1/2} the summed remainders are O(X^{1/2}(1+log X)⁷), by comparison with the eightfold divisor function summed by elementary convolution.

Apply the [fundamental lemma, Ford, Theorem 3.6](https://ford126.web.illinois.edu/sieve2023.pdf#page=38) with z = X^{1/m} for a sufficiently large **fixed** integer m. The relative sieve error can be made less than 1/2 because the level exponent divided by the cutoff exponent is m/2. The main term is at least a constant times X/(log X)⁸. For fixed k and the chosen progression, take X arbitrarily large. We obtain nonzero values with no sieving prime below z and |f(n)| ≤ X⁹. The latter threshold for X may depend on the progression. Thus at most 9m other primes outside S₀ occur. This order of quantifiers is important. No estimate for the sizes of the Chebotarev primes is needed.

Let B be the set of finite primes in S₀ together with these other primes, and put b = 5+9m. Then |B| ≤ b and Eₛ has good reduction away from B and the 2k selected primes.

## 4. An independent upper bound for rational rank

For E : y² = x³ + A x² + B₀ x, use the usual descent map α to Q×/Q×² given by x, with O sent to 1 and (0,0) to B₀. Here B₀ = H³. On E′ the analogous coefficient is C. Write a,c for the dimensions over F₂ of the two images on rational points. By [descent via the 2-isogeny](https://www.math.ens.psl.eu/~obenoist/refs/Silverman.pdf#page=350),

    r + 2 = a + c.

Indeed the images identify with the quotients by the dual and forward isogenies, respectively. Their product of orders is |E(Q)/2E(Q)| times the order of the kernel of the dual isogeny modulo the image of E(Q)[2], giving 2^{r+2} even with extra rational 2-torsion.

At a prime not dividing B₀, the valuation of a nonzero x is even. For negative valuation compare y² to x³, and for positive valuation compare it to B₀x. Thus α is supported on the sign, B and the qᵢ. Similarly α′ is supported on the sign, B and the pᵢ.

At pᵢ the reduction of E is y² = x(x−u)² with u = −A/2 nonzero. Split reduction means u is a square, by the tangent slopes at the node. A nonzero residue of x is square by the equation away from the node and by splitness at the node. For positive or negative valuation the preceding comparison also gives square unit part since B₀ reduces to u². The exceptional points obey the same square-class condition. Hence α is locally trivial at pᵢ. On E′ at qᵢ the same reasoning uses u = A, square since E has split node at zero there.

If the sign and B-coordinates of a class in α vanish, its squarefree representative is a product of qⱼ. Testing at pᵢ gives the i-th exponent equal to zero by the prescribed symbols. The transpose argument applies to α′. Both dimensions are at most b+1, so **r ≤ 2b**. This calculation uses neither 3-descent nor any expectation about the frequency of ranks.

## 5. Surviving the Frobenius conditions

Identify Eₛ[3] with V. At a selected v choose a nonzero vector u in the actual Tate line of Eₛ there. Use §2 to take a class xᵥ with inertia value u. Write w for its value at a Frobenius lift. We need to know that w lies on the **same line**.

Take the self-cup of xᵥ with the Weil pairing. By [global Brauer reciprocity](https://math.jhu.edu/~sakellar/automorphic/automorphic-20141020.pdf#page=131) the local invariants sum to zero. Away from v the class is zero or unramified, and a cup of unramified classes vanishes by cohomological dimension one of the residue field. At v the action is trivial. The two scalar characters dual to inertia and Frobenius form a basis of H¹(Q_v,F₃). Their cup is nonzero by local Tate duality and alternation. In symplectic coordinates on V, the self-cup is therefore a nonzero scalar multiple of

    det(u,w) − det(w,u) = 2 det(u,w).

The minus sign comes from interchanging degree-one classes. Both the alternating Weil pairing and the alternating scalar cup matter. Since 2 is invertible and u ≠ 0, w is a multiple of u. Changing the Frobenius lift adds a multiple of u. By [Tate uniformization](https://www.math.ens.psl.eu/~obenoist/refs/Silverman.pdf#page=455) this is exactly a local Kummer class. Indeed Eₛ(Q_v)/3 is Q_v× modulo cubes and the Tate parameter, which is already a cube. Its image is all classes valued in the Tate line.

The 2k classes are independent by reading inertia separately at each prime. Their whole span is locally Kummer at every selected prime. At other good primes outside B, unramified classes are precisely the local Kummer image, by good reduction away from three. At primes in S₀ the classes vanish. At each remaining prime of B their restrictions are unramified, in a space of dimension at most two since V has dimension two. Imposing zero there costs at most 2b dimensions in total. This gives the paper estimate for the strict-at-three Selmer subgroup. The [Kummer exact sequence](https://www.math.ens.psl.eu/~obenoist/refs/Silverman.pdf#page=340) and Vᴳ = 0 now give the claimed estimate on Sha[3].

### A direct check of the projected lower bound

Use a nonzero row λ on V and let L₀ be its field of definition. It has degree eight and the rows span V*. On the absolute group of L₀, λx is a character for each class just constructed. Restriction to the absolute group of K and conjugation recover all eight evaluations. In particular no nonzero linear combination can be lost. At a selected prime with a nonzero coefficient, a conjugate row detects its nonzero inertia value. The central −I gives antisymmetry. These characters are unramified away from the selected primes and split above 3. At all selected primes the inertia and Frobenius evaluations are evaluations on vectors in the same Tate line. At other bad primes we imposed zero. Hence the characters meet both sets of equations in the degree-24 test, even if the line test is extended to the I₆ primes too.

For completeness, adjoining the cube root of the product of all finite primes other than three with Tamagawa number divisible by three kills the remaining tame ramification over L₀. Locally at each selected prime the extension is totally ramified cubic. Restriction cannot kill a nonzero character, since L₀ has a real embedding (complex conjugation fixes a nonzero row) and lacks μ₃, so the pure cubic extension is not cyclic. Thus the dimension lower bound persists in the ordinary class group formulation.

The obstruction here is arithmetic. The large subspace already comes from locally soluble classes. A rank argument using these data would need information separating the global rational points from Sha, or a different independent constraint such as the paired 2-descent calculation.

## 6. Verification record

[Paired.lean](Paired.lean) uses the namespace `EllipticRank.Paired`. The [transcript](verification.log) records 33 declarations and their axiom dependencies. The file does not import a local theory of elliptic curves or global Galois cohomology. In particular, the final declaration takes the numerical family construction as a hypothesis.

| Declarations | Checked statements and required inputs |
| --- | --- |
| `root`, `denominator`, `inverse`, `pencil`, `weierstrass` | Polynomial identities for the coordinate transformation and rescaling, over commutative rings |
| `otherFactor`, `bezout`, `simpleL`, `simpleH`, `discriminant`, `dualFactor` | Discriminant factorization and explicit constant Bézout certificates |
| `squareAtNode`, `nodeForm` | Square abscissas in a split nodal equation over a field |
| `selfCup`, `forcedLine`, `zeroInertiaCounterexample` | Two determinant terms, collinearity under vanishing and nonzero inertia, failure at zero inertia |
| `prescribed`, `chooseLines` | Surjectivity from annihilator equality and trivial dual image, then a simultaneous choice under lifting and self-cup hypotheses |
| `rayCharacter`, `transfer`, `onePlace`, `sectionChange` | Functional on a nonzero ray vector, cocycle from the permutation and product rules, single nonzero summand and change of representatives |
| `badLift`, `roughCount` | Unique forbidden lift for a nonzero derivative and count of large factors from the product inequality |
| `solveCross`, `reverseCross`, `binaryBound`, `cap` | Paired residue matrices and rank cap under the support, square, reciprocity and isogeny-size hypotheses |
| `readSum`, `survive` | Normalized inertia readings detect the coefficients. A kernel of extra tests injects into any subspace accepting it. |
| `estimates`, `fixedBound`, `boundedRankUnboundedSha` | Dimension and quantifier consequences given the specified inequalities, with the same b for all k |

External inputs and remaining paper-level steps include the Hesse and torsion identifications, local reduction, the Selmer comparison and its ramification hypotheses, Chebotarev, ray class theory, reciprocity and duality, the sieve application, both descents and the realization of the family. The finite computations below are controls for the argument. They do not establish the arithmetic theorem or the uniform rank conjecture.

[models.gp](models.gp) uses p = (1549,5653), q = (2833,6121), s = 88846217419242. It checks the two quartics, opposite multiplicative widths, both residue matrices and the images of the eight nonzero 3-torsion points at each prime at 20 digits of local precision. Two reduce smoothly at each prime. There are 132 good-prime trace comparisons modulo three. Replacing a simple lift by the Hensel root modulo the prime squared violates the valuation condition. These primes illustrate the local model only. No splitting in the larger auxiliary fields, global cohomology class, Selmer dimension or rank has been computed for this parameter.

[controls.c](controls.c) enumerates squares independently, changes a reciprocal pair of symbols, tests every nonzero inertia direction against every Frobenius vector, and allows an extra place to cancel the local self-cup. It also checks loss of independence when one inertia column is duplicated.

Replay using the cached Mathlib checkout pinned in [verify.sh](verify.sh), C11 and PARI/GP.

```sh
set -eo pipefail
sha256sum -c SHA256SUMS
exp build -- env LEAN_NUM_THREADS=4 bash verify.sh /path/to/mathlib4 | diff -u verification.log -
```
