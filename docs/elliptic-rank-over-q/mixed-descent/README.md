# Can combining 2- and 3-descent bound rank over Q?

The two elementary upper bounds can both be arbitrarily large on the **same rank-zero curve**. This is a paper argument using the results linked below. [Mixed.lean](Mixed.lean) checks the polynomial identities, prime supply, inequalities and density transfer. The arithmetic instantiation of the transfer remains external to Lean. Uniform boundedness of rank over Q remains open.

For a prime ℓ write sℓ(E) for the dimension of Selℓ(E) minus the dimension of E(Q)[ℓ], both over Fℓ. By the Kummer exact sequence,

    sℓ(E) = rank E(Q) + dim Sha(E/Q)[ℓ].

For any b ≥ 0 the construction gives a base curve E such that for **every** a ≥ 0 a positive lower density of signed squarefree d satisfy

    rank Eᵈ(Q) = 0,    dim Sha(Eᵈ)[2] ≥ a,    dim Sha(Eᵈ)[3] ≥ b.

Density is by |d|. The constants may depend on the base and thresholds. This makes min(s₂,s₃) unbounded even after restricting to rank zero. The base varies with b. The argument uses no conjecture on finiteness of Sha, and gives no lower bound for the maximum rank. No priority claim is intended.

## Choose the base

Take k = b+3 distinct primes congruent to 1 modulo 9. Write M for their product, t = (M−1)/9 and h = t(t+1). Use the model

    E : y² + (1−t)xy − hy = x³ − hx²,      Δ = t⁶(t+1)³M.

The tangent at P = (0,0) is y = 0. Reflecting its third intersection gives 2P = (h,th). The line y = tx then gives 3P = (t,t²), fixed by negation. These points are distinct and Δ ≠ 0, so P has order six.

Use the two quotients E₂ = E/⟨3P⟩ and F = E/⟨2P⟩. We use standard [Vélu formulas](https://ocw.mit.edu/courses/18-783-elliptic-curves-fall-2025/mit18_783_f25_lec05.pdf#page=10) for the quotient maps. Here are the coefficients needed to check their application.

### The fields for 2-descent

Completing the square and setting U = x−t gives

    Y² = U(U² + αU − t³),       4α = 1+6t−3t²,
    α² + 4t³ = (t+1)³M/16.

The quotient by (0,0) in these coordinates has cubic U(U²−2αU+α²+4t³), by the usual substitution U ↦ U + α − t³/U. Its quadratic factor has discriminant −16t³. Thus

    K = Q(E[2]) = Q(√((t+1)M)),       Q(E₂[2]) = Q(√(−t)).

The first radicand is strictly between (3t+1)² and (3t+2)². Both fields are quadratic and distinct. This gives exactly one rational nonzero 2-torsion point and meets [Smith I, Assumption 1.1(2)](https://arxiv.org/pdf/2207.05674#page=3).

We also need absence of cyclic 4-isogenies **over K**. For roots r,s,z of the cubic, a Galois stable cyclic subgroup of order four doubling to (r,0) would have generators ±R with common abscissa u in K. The tangent formula gives

    (u−r)² = (r−s)(r−z).

Indeed multiplying x(2R)−r by 4Y(R)² gives the square of the difference of the two sides. For r = 0 the product is −t³, impossible in the real field K. For either other root the norm of the product is t³(t+1)³M/16. Each p dividing M occurs to exponent one, since p > 3 and p divides neither t nor t+1. This norm cannot be a rational square. This checks all three possible doubles.

### The direction of 3-descent

Translate 2P to the origin and make its tangent horizontal via x = X+h and y = Y+2tX+th. With A = 3t+1 and B = t²(t+1) the equations of E and F have the same left side Y²+AXY+BY. Their respective right sides are

    X³,                    X³ − 5ABX − B(A³+7B).

The kernel has x-coordinate zero and points (0,0), (0,−B). In Vélu's formulas the contributions for this pair are AB and B², giving the displayed coefficients. Write φ for E → F. Since A³−27B = M, the discriminants are B³M and BM³. The c₄ invariants are A(A³−24B) and A(A³+216B).

At p dividing M, B is a unit and A³ ≡ 27B. Both c₄ invariants are units and the minimal discriminant valuations are 1 and 3. The tangent cone of the reduced E at its node splits. For instance −c₆ ≡ −27B² modulo p and −3 is a square since p ≡ 1 modulo 3. At every other bad prime q ≥ 5 we have q dividing B and A a unit, so reduction is multiplicative. Here −c₆ ≡ A⁶ and the reduction is split before twisting.

## Impose finitely many conditions

Require d to be a local square at 2, 3 and every p dividing M, and a nonsquare unit at the other bad primes ≥ 5. This last condition turns split multiplicative reduction into nonsplit. Choose the real sign to give global root number +1. Indeed d is a fundamental discriminant coprime to the conductor N since d ≡ 1 mod 8 and is squarefree and a unit at bad primes. In the [root number formula](https://math.vanderbilt.edu/rolenl/ModularFormsLecture26.pdf#page=2) w(Eᵈ) = w(E)χ_d(−N), χ_d(N) is fixed and χ_d(−1) is the sign. Call this local vector the target.

Write cᵥ for the local cokernel size divided by kernel size of φᵈ. By [Bhargava, Klagsbrun, Lemke Oliver and Shnidman, Propositions 10.2, 10.4 and 10.6](https://arxiv.org/pdf/1709.09790#page=15), each selected prime gives cₚ = 3 by the ratio of the j-valuations. Other primes ≥ 5 give 1, including newly ramified good primes where the twist has type I₀*. At 2, 3 and infinity each factor is at least 1/3 by the kernel bound. Consequently

    ord₃ ∏ cᵥ ≥ k − 3 = b.

Remove d = 1,−3. The kernel characters of φᵈ and its dual are χ_d and χ_d times the mod-3 cyclotomic character. Neither is trivial. By the isogeny and dual exact sequences neither Eᵈ nor Fᵈ has rational 3-torsion. [Cassels's formula, equation (9.2)](https://arxiv.org/pdf/1709.09790#page=14) gives

    dim Sel(φᵈ) − dim Sel(dual φᵈ) = ord₃ ∏ cᵥ.

At rank zero Fᵈ(Q) is finite of order prime to 3 and the quotient by φᵈEᵈ(Q) is killed by 3. It vanishes. Hence isogeny Kummer injects Sel(φᵈ) into Sha(Eᵈ)[3], on the very curve used for 2-descent.

## Preserve the 2-descent lower bound

Let T(u) be the 2-adic valuation of the ratio of the two isogeny Selmer sizes for Eᵘ → E₂ᵘ, in that order. We use [Klagsbrun and Lemke Oliver, Theorem 1.2](https://arxiv.org/pdf/1307.7030#page=2) with its cyclic **4**-isogeny hypothesis as specified in the proof on page 10. The introductory statement omits the degree. The inequality on [page 4](https://arxiv.org/pdf/1307.7030#page=4) gives s₂(Eᵘ) ≥ T(u)−2. For every fixed L there are at least H/C signed squarefree u with |u| ≤ H and T(u) ≥ L, for all sufficiently large H. Indeed the normalized law is standard normal with scale √(log log H / 2). Even the tail above one normalized unit suffices. Over Q the characters in this ordering correspond to signed squarefree integers, of positive density by the elementary squarefree count.

The following argument avoids any independence assumption about that tail and the target.

1. At the specified places there are finitely many square-class vectors. For each vector choose one signed squarefree multiplier c carrying it to the target. Weak approximation supplies a rational number in the required open classes. Replacing it by its signed squarefree representative preserves every local class.
2. Let d = cu/gcd(|c|,|u|)². For the same c this operation is an involution. With K₀ labels and A₀ the largest |c|, every d has at most K₀ preimages and |d| ≤ A₀H.
3. By [Proposition 3.3](https://arxiv.org/pdf/1307.7030#page=5), away from the bad primes, 2 and infinity, T is a sum over odd ramified primes with weights (χ_Δ₂(p)−χ_Δ(p))/2 in {−1,0,1}. Here Δ₂ is the discriminant of E₂. Only primes dividing c change membership. The remaining finitely many local contributions take finitely many values since they depend on local square classes. Thus T(d) ≥ T(u)−M₀ for a fixed integer M₀.
4. Start at L = a+2+M₀. Every corrected d now has s₂(Eᵈ) ≥ a and the required local data for 3-descent.

By [Smith I, Theorem 1.2](https://arxiv.org/pdf/2207.05674#page=3) all but o(X) nonzero integers d of absolute value at most X have 2∞-Selmer corank zero or one. By [Dokchitser and Dokchitser, Theorem 1.4](https://arxiv.org/pdf/math/0610290#page=2) the corank is even when w(Eᵈ) = +1. Outside the exceptional set it is therefore zero on the target. Kummer bounds the rank by that corank. In particular **no identification of analytic and algebraic rank** is required.

For X sufficiently large let H = ⌊X/A₀⌋. Let W contain the exceptional parameters just described and 1,−3 up to X. Let V be the corrected outputs outside W. Then

    X ≤ 2A₀H ≤ 2A₀ C K₀ (|V| + |W|),
    4A₀ C K₀ |W| ≤ X,       hence X ≤ 4A₀ C K₀ |V|.

Every d in V satisfies both bounds on Sha by Kummer. This gives the stated count for every sufficiently large X.

## Verification record

All declarations below are in [Mixed.lean](Mixed.lean), namespace `EllipticRank.Mixed`. The [audit](verification.log) checks each theorem with warnings as errors. A row marked conditional still needs an instantiation of its hypotheses.

| Declarations | Checked statement and inputs |
| --- | --- |
| `parameters` | For every n, n distinct primes 1 mod 9, product 9t+1 with t ≥ n. Uses Mathlib's `Nat.exists_prime_gt_modEq_one`. |
| `completeSquare`, `chord`, `discriminants` | Rational polynomial identities on the displayed model. |
| `gap`, `nonsquare` | Consecutive-square bounds and integer nonsquareness for t > 0. |
| `halfTest`, `conjugateNorm` | Cleared tangent and norm identities in a commutative ring. |
| `translate`, `veluDiscriminants`, `localFactors` | Integral polynomial identities for the displayed models, for arbitrary integral inputs. |
| `changeSupport` | If both set differences lie in C and weights are in [−1,1], the score drops by at most the size of C. |
| `countCorrected`, `rescale` | Inversion given a label bounds the fibers. Raw mass and exceptional counts imply the displayed rescaled inequality for X ≥ A₀ > 0. |
| `simultaneous` | Conditional on `Inputs`, target membership, nonzero squarefree d, k=b+3 and T(d) ≥ a+2. |
| `density` | Conditional on `Transfer` at k=b+3. Constructs the output sets for every a with an eventual linear lower bound. |

The field arguments, group law and isogeny interpretation, local reduction theory, character calculations, Kummer sequences, weak approximation and distribution results are on paper. In particular `DataQ` is numerical data. There is no Lean construction of `Transfer` from an elliptic curve here. The formal result alone makes no assertion about actual ranks.

### Finite checks

[controls.c](controls.c) uses t = 2 and all 256 possible local vectors at infinity, 2, 3 and 19. It targets the all-square vector as a test of the correction alone. It checks inversion and the score bound for 2,490 signed squarefree inputs (212 vectors observed). Multiplication by 2 flips the required symbol at 19 in every output. A search up to 4,096 missed some multiplier classes. The archived test covers them with a bound of 16,384.

[twists.gp](twists.gp) independently constructs both quotients for t = 2, 4, 78, 5702. At each selected prime it checks the ordered Tamagawa numbers (1,3) and loss of the factor under a nonsquare twist. For t = 5702, d = −127 it reports

    rank interval [0,0], pairing dimension 2,
    Tamagawa products 96 and 864, rational torsion orders 2 and 2.

By the [PARI ellrank convention](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ellrank), this gives dim Sha[2] = 2. The finite Tamagawa quotient is 9. The extra local differential factor at 3 is at least one because the map on minimal invariant differentials is integral. At infinity the negative twist has trivial real kernel and the cokernel vanishes by odd degree. Thus Cassels gives dim Sha[3] ≥ 2 in this sample. This sample lies outside the chosen target at 3, where −127 is a nonsquare. The calculation uses the actual local factors. The general estimate with k = 3 alone would give only b = 0. The twist 593 has the same specified finite classes but the opposite root number. These are finite checks of the formulas, independent of the density proof.

### Replay

Use the cached Mathlib checkout at the revision in [verify.sh](verify.sh) with its pinned Lean, a C11 compiler and PARI/GP. From this directory run

```sh
set -eo pipefail
sha256sum -c SHA256SUMS
exp build -- env LEAN_NUM_THREADS=4 bash verify.sh /path/to/mathlib4 | diff -u verification.log -
```

The next issue for uniform rank is to control the **rational image** inside descent groups, or give a lower bound for their nonrational parts relative to their dimensions. Even joint growth of these two elementary bounds cannot certify growing rank.
