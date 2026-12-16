# Low rank on the residuals the projection actually needs

The [general translation lower bound](RANK.md) and [interpolation bounds](ZEROS.md) leave a concrete way out. The following construction applies to the **same G32 pools**. It uses many possible nonzero values and allows a small exceptional fraction of residuals. It identifies a particular computation that would suffice, with no assumption that computing it is cheap.

## A different matrix of scores

Fix the actual two ordered halves. Write R(u) for the number of full raw words at residual u. On the good size event their total is at most e₀ N^ℓ≤2e₀ r b⁶, with e₀ the base of natural logarithms. Set H=b⁹. Fewer than 2e₀/b³ of the residuals can have R(u)>H. Call them heavy.

On each remaining row let B_u be the set of distinct right shifts y with u−y in the left support A. The matrix

    T(u,y) = ∏_{z in B_u} (κ(y)−κ(z))

uses the quadratic point key of [the product calculation](PRODUCT.md). Fill heavy rows with ones. On every nonheavy row it has exactly the desired zeros. Its rank over F_{p²} is at most H+1 by expansion into powers of κ(y). This works even though a **fixed** function of u−y may have large restricted translation rank. The coefficients are allowed to depend on u. The formula itself would require finding the matching shifts first.

## Why the exceptional rows are dispensable

Conditional on the shared data, fixed distinct padding and signed target choices, each validation position gives a uniform residual. The expected number of attempted blocks touching a heavy residual is at most 2e₀ mL/b³. No independence within blocks is needed. Since m/b³=o(1), Markov shows with probability 1−o(1) that fewer than the [G32 deletion allowance](../g32/DESIGN.md) floor(γ² L/128) blocks touch heavy residuals, where γ=1/128. Intersect this event with the simultaneous deletion guarantee. Even an algorithm that behaves arbitrarily at heavy residuals retains dimension one provided it returns the prescribed first answer on every nonheavy one, rejects invalid actual rows, and keeps distinct occurrences. Every unchanged block is still present. The upper bound on tag dimension holds for every valid added row. No heavy-row test is needed.

## A sufficient set of numerical answers

Encode each **full raw word** I by its ordered image bits, a string of length t=ℓ ceil(log₂ w)=b+6 log₂ b+O(ℓ+1). For large b this fits into two chunks of at most floor(log₂ p) bits. Embed these as the two coefficients of c(I) in F_{p²}. The map is injective and can be inverted by range checks and reconstructing the original string. Each chunk is an integer sum of its disjoint bit contributions. Thus c(I) is a sum of known single-slot contributions in this field. It uses no coordinate relative to a group generator. The all-zero word is allowed.

Suppose we can compute, for the requested u,

    S_j(u)=Σ_{I of sum u} c(I)^j,         0≤j≤H,

taking the zeroth power as one. Since H<p eventually, on a nonheavy row S₀ gives the actual count k. Form the monic polynomial Z^k+q₁Z^(k−1)+…+q_k by

    q₀=1,     q_j=−(Σ_{i=1}^j S_i q_{j−i})/j.

These are Newton identities, obtained by the logarithmic derivative of ∏_I (1−c(I)z). Including k restores any zero root. The roots of the monic polynomial are exactly the distinct raw addresses. Extract them by finite-field root finding, check that there are k distinct ones, decode and verify every affine slot and group sum, then take the first in the original bit order. A physical collision at that first answer rejects the block as in G32. A zero count gives no answer. Witness identification now uses only poly(b) additional work and storage per row.

For arbitrary input coefficients, reject a reported count outside [0,H]. For 1≤k≤H first check divisibility of Z^(p²)−Z by the candidate using modular powering. A divisor splits into distinct linear factors. Random polynomials modulo each nonconstant factor of degree ≥2 give independent uniform values at its distinct roots by interpolation. Taking a half-order power and a gcd splits off the square values with constant probability. Repeat to completion and check roots. This costs expected poly(b), also on heavy rows. See [MIT 18.783, root finding](https://math.mit.edu/classes/18.783/2023/LectureNotes3.pdf#page=22). Count wraparound in characteristic p can cause heavy rows to be missed. The deletion argument handles this explicitly.

## Where the price is

With formal symbols [P] satisfying [P][Q]=[P+Q] and individual address contributions c_i, the requested answers are the coefficients of [u] z^j times j! in

    ∏_{i=1}^ℓ ( Σ_{P in pool i} [P] Σ_{j=0}^H c_i(P)^j z^j/j! ) modulo z^(H+1).

This follows from the binomial theorem. The input has N poly(b) bits and the desired output on M=mL residuals has N poly(b) bits. No dense group index is supplied. Direct enumeration of both halves with dictionaries, visiting all matching address pairs and computing their moments, costs poly(b)(W_j+W_{ℓ−j}+M min(W_j,W_{ℓ−j})+Σ_u R(u)) for a split after j slots. Here W_j=N^j and the last sum counts requested residuals with repetition. Its expectation is O(M b⁶) by uniform marginals and the total volume bound. The dictionary costs poly(b)(W_j+W_{ℓ−j}) bits and the aggregates can be streamed. A dense group-algebra array already has r positions. Neither calculation is subpower. The short output and the rank construction do not furnish a short way to extract these specified coefficients.

[Exact checks](moments34.py) use small fields and explicit enumeration including heavy cases. A cheaper calculation of the moments, or directly of the address polynomial on these rows, is the next research question.
