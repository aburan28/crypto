# What survives all 2-power descents over Q?

**Uniform rank remains open.** The results here are conditional Lean deductions from arithmetic theorems, including a specialization of Smith's distribution theorem. They concern the dimensions of Selmer images. Rational point searches, the equations of the curves and other arithmetic tests can distinguish curves with identical initial dimensions.

## A rank-two curve that cannot be recognized by any finite prefix

Let E_d be y² = x³ − d²x for a nonzero integer d. Index the pure Selmer ranks R(d,i) by i = 0,1,… for levels 2,4,8,… in Smith's convention below.

* For d = 41, rank is two and every R(41,i) is two.
* For **each** n ≥ 0 there is a twist of rank zero with R(d,i) = 2 for every i ≤ n and R(d,n+1) = 0. On that same twist, the 2-primary Tate–Shafarevich group has order 2^(2(n+1)) and exponent 2^(n+1). Its finiteness is a consequence for these examples.
* Thus any test using only these ranks that halts on the sequence at 41 can be wrong about whether rank is zero. Its finitely many queries have a largest index, even if it chooses indices adaptively or skips indices. A rank-zero twist gives exactly the same replies. The Lean statement uses the corresponding local constancy condition at the sequence for 41. It requires no uniform bound on the stopping time.

This goes beyond the obstruction to using one fixed depth in [the earlier proof](../finite-depth/README.md). It is compatible with the existence of a uniform rank bound. It gives no lower bound above two for rational ranks.

## The part of the bound that is rational

For any E/Q, let r be its rank, A = Sha(E/Q), T the rational torsion, and S = Sel₂(E)/δ₂(T). Write I_n for the image of the **full** Selmer group at level 2^(n+1) in S. Then I₀ = S. Define

    L_n = {a ∈ A[2] | a = 2^n b for some b ∈ A}
    L_∞ = intersection of all L_n
    C_n = |I_n|.

The [Lean development](Tower.lean) gives the following conclusions with the Kummer data described below.

1. A class x belongs to I_n exactly when its image π(x) belongs to L_n. Every such obstruction has 2^r preimages. In particular C_n = 2^r |L_n|.
2. The images stabilize for each E. The intersection has size 2^r |L_∞|. Each element of L_∞ admits a single compatible infinite chain of halves. To see the compatibility issue, consider every possible first half. There are finitely many by finiteness of A[2]. If none had arbitrarily deep lifts, the maximum of their failure depths would obstruct a lift of the original class. Repeat with a half that has arbitrarily deep lifts.
3. The image has already stabilized at n exactly when 2^n takes A[2^∞] into its divisible subgroup. In particular, some finite depth gives **exactly** the rational image if and only if A[2^∞] is finite. Equality at two consecutive depths alone is insufficient.
4. The product of C_i over 0 ≤ i < n equals 2^(rn) |A[2^n]|. Indeed, multiplication by 2^i on A[2^(i+1)] has kernel A[2^i] and image L_i. The Lean proof counts these fibers directly. If C_n = 1, rank is zero and this product gives the entire 2-primary order. For a previous constant interval of positive dimension k ending at n−1, the exponent is exactly 2^n since a nonzero class was still present at n−1.

For the terminology in (3), the formal predicate `Deep` asks only for a 2^j-th preimage for every j. The compatibility argument works for any starting class. For a 2-primary starting class, the union of the cyclic groups of the successive halves is a divisible subgroup. Doubling is surjective on the union and odd multiplication is invertible on each finite cyclic subgroup. Conversely every element of a divisible subgroup is deep. This interpretation uses no conjecture on Sha.

**The remaining quantifiers.** A uniform bound B over Q is equivalent to requiring, for every E/Q, some n depending on E with C_n ≤ 2^B |L_∞|. This is `Data.rank_criterion` applied curve by curve. An upper bound on the permanent image alone would suffice. Treating all its elements as rational would require additional information about L_∞. The criterion does not estimate either side uniformly. A bound on average rank does not control all exceptions.

## Arithmetic inputs outside Lean

Use [Fisher, §2, equation (3)](https://www.dpmms.cam.ac.uk/~taf1000/papers/ctp.pdf#page=3) at each multiplication isogeny, the Mordell–Weil theorem and [Selmer finiteness](https://www.jmilne.org/math/Books/EC2.pdf#page=118). The following interpretation of `Tower.Data` is external.

* `rank`, `kum`, `independent`, `pi`, `two`, `onto`, `exactness` come from the exact sequence with kernel E(Q)/(2E(Q)+T) and quotient A[2]. Choose coordinates on the free part modulo 2. Quotient by the image of **all** torsion, including when rational 4-torsion is present.
* `H n` is Sel at level 2^(n+1). `reduce` uses multiplication by 2^n on coefficients followed by projection to S. `obstruction` maps to A. Naturality gives `across` and Kummer exactness gives `cover`. Adding the higher Kummer class of a rational representative gives `adjust`. No upper bound on the size of A is assumed.
* `Mirror.link` identifies C_i with 2^R(d,i). Here R denotes [Smith I, p. 2](https://arxiv.org/pdf/2207.05674#page=2), counting full-order cyclic factors after quotienting by the Kummer image of T. To justify the identification, inclusion of E[2] into E[2^(i+1)] induces an injection from S into the higher torsion quotient. Indeed a class becoming a torsion Kummer class must map to zero in A, hence is δ₂(P). Its image is δ at the higher level of 2^i P. If 2^i P lies in T + 2^(i+1)E(Q), then P lies in T + 2E(Q) by passing to the free quotient. The composite of reduction with this injection is multiplication by 2^i on the higher quotient. By finite abelian group structure its image has size 2^R(d,i).
* `Depth.Distribution` is the positive-mass profile specialization of [Smith I, Theorem 1.5](https://arxiv.org/pdf/2207.05674#page=4). The split cubic satisfies case (3) since the three products −1,2,2 are nonsquares. See [Smith II, Example 3.1](https://arxiv.org/pdf/2207.05143#page=11) and the [derivation of the profile law](../finite-depth/README.md). `match_prefix` uses the previously audited `Depth.plateau_exists` with m = 1. The parameter law counts signed integers, allowing repeated isomorphism classes. The unused zero index of the data family can be filled by any valid curve data.

## The two explicit twists

For d = 41, take T₀ = (0,0), T₄₁ = (41,0), P = (−9,120) and Q = (841,24360). Use the [complete 2-descent homomorphism](https://math.bu.edu/people/drhast/Notes/Math844-elliptic-curves-notes.pdf#page=118) with square classes x and x−41. At a root replace the zero component by the product of the two differences from the other roots. Read the sign of the first component (negative gives 1), its 41-adic valuation, the 41-adic valuation of the second component and its 2-adic valuation, taking valuations modulo two.

| Point | Square classes | Four bits |
|---|---|---|
| T₀ | −1, −41 | 1010 |
| T₄₁ | 41, 2 | 0101 |
| P | −1, −2 | 1001 |
| Q | 1, 2 | 0001 |

All 16 sums have distinct bit strings. The group E₄₁(Q)/2E₄₁(Q) has order 2^(r+2), so r ≥ 2. Since 41 is prime and 1 modulo 8, [Monsky's matrix](https://arxiv.org/pdf/1511.03810#page=3) is the zero 2-by-2 matrix. Hence S has order four by the external identification, as in the [elementary proof](../README.md). Thus r = 2. The interpretation of the table as a homomorphism, the group order and the Monsky identification are external. The Boolean injection, coordinates and deductions are checked in Lean.

For 113 the necessary direction of [Tunnell's theorem](https://sites.math.rutgers.edu/~zeilberg/EM22/JT1983.pdf#page=2) suffices. Positive rank would force the number of integer solutions to x²+2y²+8z² = 113 to equal twice the corresponding count with coefficient 32. The two counts are 32 and 24. The bounds |x| ≤ 10, |y| ≤ 7 and |z| ≤ 3 follow by bounding each nonnegative term separately. Lean checks the box counts by kernel reduction and derives rank zero given the specialized necessary condition. No BSD converse enters. The equality in the first two Selmer bounds for this particular pair is a separate [PARI ellrank](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ellrank) check. Its second return value is R(d,1) and adding the third gives R(d,0). The interval [0,2] alone does not settle 113.

## Proof and test record

All declarations below have prefix `EllipticRank.`. The table lists conditional Lean results. The arithmetic interpretations in the preceding sections remain outside the checker.

| File and namespace | Declarations | Checked input and conclusion |
|---|---|---|
| [Tower.lean](Tower.lean), Tower | `cutoff`, `shorter`, `deep_half`, `coherent`, `deep_add` | Finite choice on a decreasing family, compatible halves under finite A[2], closure under addition |
| Tower | `exponent_criterion`, `finite_killed`, `bound_primary`, `finite_primary_iff` | Detect the residual exponent and finiteness using only finite A[2] |
| Tower.Data | `image_iff`, `permanent_iff`, `finite_two`, `stabilization`, `stable_iff` | Kummer data and finite S give the lift test and exact stabilization condition |
| Tower.Data | `fiber_card`, `size`, `killed_step`, `count_bounds`, `count_step`, `count_product` | Counts of fibers and kernels, with explicit torsion adjustment |
| Tower.Data | `last_level`, `plateau` | Trivial final image, preceding positive constant dimensions, order and exponent |
| Tower.Data | `rank_criterion`, `finite_certificate`, `exact_depth_iff` | Corrected bound and equivalence between exact finite descent and finite primary part |
| [Mirror.lean](Mirror.lean), Mirror | `coordinates`, `independent`, `points_lower`, `rank41` | Arithmetic identities, injectivity, lower bound from the supplied Kummer readout, all levels at 41 given the lower bound and Monsky input |
| Mirror | `obstruction113`, `rank113` | Ternary counts and the necessary condition |
| Mirror | `match_prefix`, `no_local_decision` | Kummer data, link, Smith law and the inputs at 41 give the rank-zero witnesses and rule out a finite decision at 41 |

[controls.c](controls.c) counts the ternary representations over a larger box, extracts all four tags directly, and detects a dropped sign. It also enumerates 392 models. The rational rank runs from zero to three, two cyclic summands have orders from one to 64, and an optional divisible summand is represented by its exact order-2^(n+1) subgroup at each depth. The test enumerates reduction, changes coordinates and compares the resulting image sizes against the order formula through depth seven. One extra doubling and omission of the rational adjustments are negative controls. Equal consecutive images occur 1,036 times before the true limit. These are abstract group checks. Existence of a curve realizing any synthetic model is not presumed.

[rank.gp](rank.gp) checks both curves independently. [verify.sh](verify.sh) pins the earlier [Depth.lean](../finite-depth/Depth.lean) by digest. It compiles both dependencies and the new application with warnings fatal and checks 44 axiom reports against propext, Classical.choice and Quot.sound. The [transcript](verification.log) includes the native controls.

With cached Mathlib at `56a005855ea17e0b0958f73ec801ae140b0a1679`, Lean 4.35.0, Bash, C11 and PARI/GP, run from this directory

```sh
set -eo pipefail
sha256sum -c SHA256SUMS
exp build -- bash verify.sh /path/to/mathlib4 | diff -u verification.log -
```

Omit the lab host wrapper `exp build --` elsewhere. No library build is required.
