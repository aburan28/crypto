# Tangent energy after #8297

This starting plan led to the finite identity in README.md. The final
certificate keeps the exact cost differences in the chosen basis.

Use the averaged H and A on a chord from the base optimizer.
Instead of bounding the inverse of the bordered matrix, seek a
positive diagonal penalty R with H + Aᵀ R A positive definite.
For active slack σ and omission correction δ this gives

    uᵀHu = uᵀ(H + Aᵀ R A)u − (σ−δ)ᵀR(σ−δ).

Choose R_ii so R_ii σ_i ≤ p_i using the individual row variation
estimates. Normalizations have no slack so these two penalties
can be much larger. The optimization target for the proof is a
small maximum diagonal of the inverse of the positive matrix.

Form a point basis V whitening the base penalized matrix. For
each retained coordinate differentiate the two averaged terms
before bounding, retaining the 1/3 and 1/2 factors of #8297.
In the penalty expansion the term (ΔA)ᵀR(ΔA) is positive and
can be discarded. A symmetric enclosure of

    Vᵀ[ΔH + A₀ᵀR ΔA + ΔAᵀR A₀]V

therefore suffices for a relative lower bound. If the loss is
less than one, convert directly to entry bounds via the squared
row norms of V. Test this first on the failed scale-zero slab
at excess 1e-10. Separate the two exact normalizations if their
large penalties dominate the interval width.
