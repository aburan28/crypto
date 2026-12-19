# A degree-24 class group test for rational rank

**Paper argument with partial Lean verification.** Given any elliptic curve over Q, one can choose a curve E in its rational isogeny class and a field F of degree at most 24 such that

    rank E(Q) ≤ dim Hom(Cl(F), F₃) + 2.

Only one auxiliary field is used. Its definition below involves the mod 3 representation and component orders. The extension of the base field is auxiliary throughout. No claim of priority is intended.

The raw bound is unbounded even on rank-zero curves. On a family with full residual image, the same problem persists after imposing antisymmetry, descent from a ray class character of a degree-eight subfield, and the required inertia lines at arbitrarily many bad primes. The lower bound for this more selective space is k−2 for k prescribed primes. This leaves a specific linear test on Frobenius values. We do not know a uniform bound after that test. The general boundedness question remains open.

## Choosing the representation

Use V = E[3], K = Q(V), G = Gal(K/Q) inside GL₂(F₃). The determinant χ is the nontrivial cyclotomic character by the Weil pairing. Put b = dim Vᴳ, either zero or one. If V has a line with character χ and b = 0, first quotient by this line and start with the resulting curve. Indeed the quotient V/χ gives a rational subgroup of order three on that curve, so b becomes one. A rational isogeny preserves rank. We use the [isogeny, Weil pairing, reduction and Kummer results of Silverman](https://www.math.ens.psl.eu/~obenoist/refs/Silverman.pdf), Chapters III, VII and X.

Choose a nonzero row λ on V whose G-orbit spans the dual. Such a row exists since a nonscalar element cannot fix all four lines. An element of determinant −1 is nonscalar. Put L = K^{Stab(λ)}. Its degree is the orbit size, at most eight. One can equivalently take a field of definition of a single point on the quadratic twist by −3 since V* ≅ V ⊗ χ by the pairing.

Write T for the primes q ≠ 3 where the rational Tamagawa number of E is divisible by three. Let

    a = ∏_{q∈T} q,           F = L(∛a),          D = K(∛a).

The empty product is 1. Since μ₃ lies in K, D is Galois over Q. The bound [F:Q] ≤ 24 does not require F to be Galois.

## Restriction can lose at most b dimensions

For a global V-valued cocycle c, restrict to the absolute group of L and apply λ. This is an additive character since λ is fixed there, and a coboundary gives zero. Restrict that character further to F. We claim the resulting map from H¹(Q,V) to H¹(F,F₃) has kernel dimension at most b.

If its value is zero, then λc vanishes on the absolute group of D. There c is an equivariant homomorphism. Conjugating and using two independent orbit rows gives c = 0 there. Consequently on the absolute group of K the cocycle factors through Gal(D/K), which is either trivial or a line of character χ by the action on ∛a. By inflation-restriction the total possible loss is at most

    dim H¹(G,V) + dim Hom_G(χ,V).

Here is the check that this sum is at most b for the chosen E.

* If 3 does not divide |G|, averaging gives H¹ = 0. A χ-line has a trivial complement.
* Otherwise a Sylow 3-subgroup U has order 3 and acts by a nonidentity unipotent. Restriction to U is injective on H¹ by the prime-to-three index. The dimension of H¹(U,V) is at most one, since a cocycle is determined by its value at a generator and coboundaries give a line. A χ-line can only occur for b = 1 by our isogeny choice. In that case the two lines would split V, contradicting the presence of U.
* For b = 0 we still need H¹ = 0. In the irreducible case a conjugate of U has a distinct fixed line. The two groups supply the upper and lower elementary matrices in that basis and hence −I. In the reducible case the diagonal characters are α and χα, both nontrivial. Indeed a trivial quotient would give a χ-submodule. The two nontrivial characters are distinct, so a group element has both diagonal entries −1. Its cube is −I. In either case comparing c((−I)g) with c(g(−I)) shows c is a coboundary because 2 is invertible.

This explains why the isogeny step and the choice of row matter. A single projected character over an arbitrary row field need not detect all the directions.

## Ramification and the finite bound

Use S = Sel₃(E/Q). By the Kummer sequence r+b ≤ dim S where r is the rational rank. Let S₀ be the kernel of localization at 3. The dimension lost is at most 1 + dim E(Q₃)[3] ≤ 2, using the open formal subgroup and μ₃ ⊄ Q₃. For c in S₀ the projected character over F is unramified.

* At 3 the class is zero. At q away from 3 and T a point may be moved to the identity component by subtracting a rational triple. A third of the resulting point exists over the maximal unramified extension by division on the connected special fiber and lifting in the formal group. The restricted cocycle is a coboundary on inertia and the row kills it.
* At q in T the absolute ramification index of every completion of F above q is divisible by three, because v_q(a) = 1. In absolute inertia I over Q_q the pro-3 Sylow subgroups are procyclic Z₃, by the [description of tame and wild inertia](https://math.bu.edu/people/medved/Mathwriting/GaloisRepsCourse_AlexAnna_Exercises.pdf#page=2). A pro-3 Sylow of the inertia over F sits inside one of I with index divisible by three. Indeed that index is the 3-part of the inertia index, by passage to finite quotients. Its elements are cubes g³ in the larger pro-3 group. The image of g on V is I₂+N with N² = 0. Thus

      c(g³) = (I₂ + g + g²)c(g) = 0.

  This holds even if the original inertia action is nontrivial. The projected character kills this Sylow subgroup, so it kills the entire inertia over F. This argument includes q = 2.
* Order-three characters give no condition at infinity.

By [unramified class field theory](https://math.mit.edu/classes/18.785/2021fa/LectureNotes28.pdf) the map on S₀ therefore lands in C = Hom(Cl(F),F₃). Its kernel has dimension at most b. For any linear test P on C known to vanish on this image,

    r + rank P ≤ dim C + dim loc₃(S) ≤ dim C + 2.                 (1)

Taking the zero test gives the proposed degree-24 bound. Neither this deduction nor the examples assume that Sha is finite.

## Where the bound loses information

Suppose G is full and k ≥ 1 primes q in T have split multiplicative reduction, valuation three of the minimal discriminant, and V trivial over Q_q. Call these primes selected. Each splits completely in L, with the eight primes above it labeled by the nonzero rows of V after choosing a common decomposition group. Complex conjugation fixes two rows, so L has signature (2,3) and does not contain μ₃. The central −I induces an involution ι on L interchanging opposite rows. Its fixed field has degree four and signature (2,1), since complex conjugation fixes the two eigenlines.

Use the following subspace R of ray class characters of L with values in F₃.

1. Allow only tame ramification over T. Require no ramification at a place whose ramification index over Q is divisible by 3.
2. Require antisymmetry under ι, namely ψ ∘ ι = −ψ.
3. At each selected prime choose a basis with first vector along the Tate μ₃-line and a common local inertia generator for the order-three characters. Record the values at the four rows (1,0), (0,1), (1,1), (1,−1). Require the pattern (u,0,u,u) for some u. The other four values are their negatives.

The projected characters of S₀ over L satisfy these conditions. The same Sylow argument as above applies at places already ramified with index divisible by three. Conjugating the cocycle by a lift of −I changes its sign up to a coboundary killed by λ. At a selected prime the Kummer cocycle has values on the Tate line, because a point on the [Tate curve](https://www.math.ens.psl.eu/~obenoist/refs/Silverman.pdf#page=455) is represented by a local unit or uniformizer power times a unit, and a cube root of the representative supplies a third of the point. The torsion is rational locally, so the coboundary ambiguity vanishes there. Transport to the eight places evaluates this same cocycle by the eight rows. The pattern follows.

Restriction embeds R into C. Indeed, at every allowed ramified place the extension F/L is totally ramified of degree three, killing tame order-three ramification. A nonzero character lost on restriction would give a cyclic cubic subfield over L contained in F. This is impossible since F/L is a non-Galois pure cubic extension, as seen at any selected place and from μ₃ ⊄ L. In particular the following is an ordinary class group obstruction.

### Lower bound after imposing all selected inertia lines

Restrict further to characters ramified only at the selected primes, and first omit condition 3. For the squarefree modulus of all their lifts, the [ray class exact sequence, Theorem 21.8](https://math.mit.edu/classes/18.785/2021fa/LectureNotes21.pdf#page=5) injects the residue unit groups modulo the image of global units into the ray class group. On the 3-primary part, passage to the negative eigenspace is exact by the idempotent (1−ι)/2. Each selected prime supplies four pairs of residue units, hence four dimensions modulo cubes in this eigenspace. The negative part of global units costs at most two dimensions by Dirichlet's unit theorem. In fact the unit ranks upstairs and in the fixed field are four and two, and L has no third roots of unity other than 1.

Thus the negative part of the ray class group has 3-rank at least 4k−2. Here the rank of a subgroup of a finite abelian group is bounded by the rank of the ambient group by taking 3-torsion. We do **not** need every residue character to extend as an order-three character. Dualizing the whole ray class group preserves this dimension. Condition 3 imposes at most three linear equations per prime. It follows that

    dim C ≥ dim R ≥ k−2.

Even imposing splitting at every prime above 3 costs at most eight more dimensions, so the lower bound still diverges. Extra primes in T do not enter the lower bound.

### Frobenius test

On R, choose common local Artin symbols for a uniformizer at each selected q, using the same local identifications as for inertia. The four evaluations must again have the shape (v,0,v,v) for a projected Kummer class. Let P collect the three discrepancies (b,c−a,d−a) for each four-tuple (a,b,c,d). Different common uniformizers give the same discrepancies on R by the inertia lines. Equivalently use Frobenius over F at the eight lifted places with the common local identification, since the residue degree is one and changing lifts adds an inertia pattern. As above,

    rank E(Q) ≤ dim R − rank P + 2.

To bound dim ker P by B on this family requires rank P ≥ k−2−B. The k−2 lower bound concerns the space **before** P. Whether the Frobenius tests remove enough dimensions is unresolved. Even a positive answer on the family would leave other curves to handle.

## Realizing arbitrarily many selected primes at rank zero

Choose k distinct primes q > 11 congruent to 1 modulo 12. By the Chinese remainder theorem take an integer B with

    B ≡ 2+q³ mod q⁴ at every selected q,
    B ≡ 1 mod 5,       B ≡ 0 mod 7,       B ≡ 13 mod 121.

On y² = x³ − 3x + B we have c₄ = 144 and Δ = −432(B²−4). At each q the reduction is a node at (1,0) with tangent slopes ±√3, split by quadratic reciprocity. The valuation of Δ is three. The Tate parameter has leading term 1/j = Δ/c₄³, so its quotient by q³ has residue −432·4/144³ = (−1/12)³. It is a local cube by Hensel lifting. Since μ₃ is rational locally, all 3-torsion is rational there.

The cubic has no root modulo 5, excluding rational 2-torsion. The trace at 7 is zero by pairing opposite abscissas. The characteristic polynomial on V there is X²+1 modulo 3, irreducible. At 11 the discriminant valuation is one. A transvection occurs on inertia by Tate uniformization after at most an unramified quadratic extension. Irreducibility and the determinant then give full GL₂(F₃). All these properties persist under quadratic twists locally square at 5, 7, 11 and the selected primes.

For this fixed base with conductor N take signed squarefree twists locally square also at 2, 3 and every bad prime. One may impose residue 1 modulo 8 and all specified odd primes, and choose the sign to make the [twist root number](https://math.vanderbilt.edu/rolenl/ModularFormsLecture26.pdf#page=2) +1 by the factor χ_d(−N). These conditions have positive density for each fixed k. By [Smith, Assumption 1.1(1) and Theorem 1.2](https://arxiv.org/pdf/2207.05674#page=3) the 2∞-Selmer corank is zero or one outside a density-zero set. By [Dokchitser and Dokchitser, Theorem 1.4](https://arxiv.org/pdf/math/0610290#page=2) it is even for these twists. Hence there exist rank-zero examples for every k. No uniformity in Smith's exceptional set as the base changes is needed.

## Audit boundary

[The Lean file](Cubic.lean) uses namespace `EllipticRank.Cubic`. Its [21 theorem reports](verification.log) cover the following implications.

| Declarations | Scope |
| --- | --- |
| `separate`, `evalMul`, `insensitive` | Two independent rows detect a vector. A fixed row turns a cocycle into a character on its stabilizer and kills coboundaries. |
| `conjugate`, `detect` | Given normality, trivial action on the subgroup and two independent conjugates, vanishing of one projected character forces vanishing on the subgroup. |
| `throughRadical`, `noCyclo` | Factorization given a surjective cubic character and kernel containment. Given the conjugation laws, absence of a cyclotomic vector forces zero. |
| `cube` | Cubic cocycle norm with the square-zero action condition on the vector |
| `filtered`, `rankUpper`, `fieldDegree` | Rank-nullity deduction of (1) from the dimension, kernel and test hypotheses, and degree arithmetic |
| `localLine`, `missingRow` | Exact local equations and a counterexample upon dropping one |
| `selectedPrimes`, `model`, `leading` | Supply of primes using Mathlib's theorem for residue 1, discriminant identity and leading cube |
| `antiLift`, `inertiaLower`, `rayLower`, `unboundedInertia`, `gap` | Negative eigenspace lift, dimension deductions under the stated ray and rank inputs, transfer given the family and necessary size of the final test |

The Galois, isogeny, local field, class field, unit rank, twist distribution and parity arguments are on paper. The Lean checks do not construct the Selmer group or instantiate the arithmetic comparison. Independent review of the arithmetic is still needed.

[controls.c](controls.c) enumerates all 55 subgroups of GL₂(F₃), tests the 40 with surjective determinant and computes H¹ by row reduction on all cocycle relations. It checks the loss against b after excluding the four groups requiring the isogeny step. It detects rows with insufficient span, a wrong exponent in the inertia norm and a missing local equation.

[models.gp](models.gp) uses the separate family with coefficients [3t,0,t³−1,0,0]. The two linear factors of the 3-division polynomial give two invariant lines and the rational point of order three makes K = Q(μ₃). A spanning row has L = K. For t = 2, 3, 8, 9 the script compares [PARI rank intervals](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ellrank) with [certified](https://pari.math.u-bordeaux.fr/dochtml/html/General_number_fields.html#bnfcertify) degree-six class groups. Separately it checks a degree-eight row polynomial for the CRT example at 13. Changing the leading unit gives two linear and two cubic factors in place of eight linear factors. No degree-24 class group is computed here.

### Direct Frobenius experiments

[ray.gp](ray.gp) computes the test over L in three additional examples with T = {13}. These results are **conditional on PARI's unverified degree-eight class and unit data**. They are separate from the certified sextic cases. We selected small cases with different outcomes after trying several coefficients, so these are controls and carry no frequency interpretation.

| B in x³ − 3x + B | Negative ray dimension | After inertia | After Frobenius |
| --- | ---: | ---: | ---: |
| 2199 | 2 | 0 | 0 |
| −2195 | 2 | 1 | 1 |
| 17578 | 2 | 1 | 0 |

We form L using the ordinate Y of the generic nonzero 3-torsion point on the twist by −3, recover X by polynomial gcd and use Y ↦ −Y for ι. The twist is locally trivial at 13. The eight places have degree one. The two rows vanishing on the Tate line correspond to smooth reduction. For the other six the component sign is given, up to simultaneous reversal, by the branch through the node (−3,0). Indeed the two branches have Y/(X+3) reducing to ±2, since −9 ≡ 4 modulo 13. Blowing up the node of this split I₃ fiber separates the two nonidentity components. In the chart X+3 = 13u, Y = 13v, the special fiber has v² = 4u². The two coordinates cannot both vanish modulo 13 because the constant term after division by 13² has valuation one. Thus the branch distinguishes the two components. The component homomorphism on the torsion plane and evaluation on a generator of the Tate line are nonzero linear forms with the same kernel.

The ray modulus is 13. For each place choose a CRT element congruent to 2 there and 1 elsewhere, then another congruent to 13 there and 1 elsewhere, all modulo the respective squared primes. The principal ideal of the first and the principal ideal of the second divided by that prime give the two columns of local symbols, up to common inversion. The residue of 2 generates the order-three quotient of the units. We impose the group orders and the negative eigenspace equations, then annihilate the kernel of the component row on the two sets of columns in turn. Multiplying the common uniformizer by 2 does not change the final dimensions. The third case would give an incorrect dimension if the Frobenius equations were omitted.

To replay using the cached Mathlib revision in [verify.sh](verify.sh), C11 and PARI/GP, run

```sh
set -eo pipefail
sha256sum -c SHA256SUMS
exp build -- env LEAN_NUM_THREADS=4 bash verify.sh /path/to/mathlib4 | diff -u verification.log -
```
