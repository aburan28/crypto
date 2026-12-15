# Reusable score vectors with unrestricted dependence on fresh values

Here is a second restriction on the **actual** G32 law. This one permits high-degree or nonalgebraic operations on the validation points. It asks what a common linear space of scores can accomplish when the decoder needs a perceptible share of their squared magnitude on correct partners.

Split the ℓ positions into d left and ℓ−d right positions. Let A be the support of the left sums. Index right words by j and write y_j for their sums, keeping repeated values. For a residual u the correct partners are

    H(u) = { j : u−y_j belongs to A }.

Allow all raw choices, even invalid ones, making the requirement weaker. The residual for a fresh x is a bijective affine function of x after fixing the earlier data. The choices within A and across right words need no independence.

After seeing all shared data, targets and validation slice signs, prepare a space W of complex vectors on the right words, of dimension D or less. It can be represented implicitly. Even the choice of this space can depend on the entire fresh batch via S arbitrary bits selecting among at most 2^S prepared possibilities. The search may now choose a different nonzero v in the selected space for each position, with arbitrary nonlinear dependence on **all** fresh inputs, internal history and local computations. A position is served at level ρ if

    Σ_{j in H(u)} |v_j|² ≥ ρ Σ_j |v_j|².

This includes exact nonzero indicators, nonempty scores supported entirely on correct partners and decoders sampling from normalized squared amplitudes that require conditional success ≥ρ. For several spaces available together use the sum of their dimensions. A polynomial number of alternative splits can also be included by adding their individual bounds.

## Trace calculation and postselection

Let P_W be the orthogonal projector and λ_j its j-th diagonal entry. Cauchy–Schwarz applied to P_W e_j gives |v_j|²≤λ_j ||v||². Uniform u makes the expected sum of λ_j over H(u) equal to

    |A| Σ_j λ_j / r ≤ |A|D/r.

Therefore the probability that **any** choice of v serves an independent position at level ρ is at most min(1,|A|D/(ρ r)). The upper event depends on u and the space alone. This permits adaptive choices of vectors after inspecting every input.

Suppose a search requires service at this level for each endpoint of its verified combination. Outside the [support exceptions](SUPPORT.md) at least k=floor(N/(2b⁹⁶)) of them can be chosen in proper subsets of the slices. For a fixed space and subset those residuals are independent uniform. Union over the choices gives upper probability

    o(1) + 2^S binom(M,k) (|A|D/(ρ r))^k.

Thus constant success with S=O(k log b), ρ≥1/poly(b) requires D≥r/(N^d poly(b)) since |A|≤eN^d. This is within polynomial factors of the **entire right word count** on the good list sizes. It applies also when only a fixed positive fraction of active endpoints require service, adjusting k by a constant. For a balanced split the scale is √r up to polynomial factors and one rounding slot.

## Comparison and escape

The full coordinate space always works. The exact score j↦1{u−y_j in A} has level one whenever there is a hit. An explicit table for A with first witnesses and an ordered traversal of right words realizes these scores at [the stated enumeration cost](COSTS.md). A high-dimensional space may also have a short implicit program, so the dimension estimate alone cannot charge that program's running time.

Even dimension three suffices to encode a chosen maximum. Given a successful address j₀, the score −(j−j₀)² lies in the span of 1,j,j² and singles out j₀. It has zero squared mass at the winner. Computing j₀ by a full scan first makes this a costly example, yet it disproves an inference based only on the dimension of an argmax score. A zero detector, signed cancellation, a rare-event conditional sampler or an implicit optimizer needs its own analysis. [The rational test](trees33.py) checks the trace identity with repeated right values, the pointwise estimate and this maximum example.
