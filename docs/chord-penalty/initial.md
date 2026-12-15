# A lower bound that keeps the penalty square

Write V=V₀+L for the active residual chord in the proposed
frame, with V₀ the base derivative. In the lower bound keep
V₀ᵀWV₀ and the two mixed terms but drop the positive matrix
LᵀWL. The mixed terms can be combined with the priced energy
before taking absolute values, using

    Q + VᵀWV ≥ Q + V₀ᵀWV + VᵀWV₀ − V₀ᵀWV₀.

The right side is affine in the variable chord. First compare
the power estimates on the initial slab at h=10⁻⁴ with identical
entry radii. Then expand the mixed terms per cell, collecting
the repeated coefficients of cost increments before interval
evaluation. The inequality is in quadratic form order, so
one must test the symmetric part of the right side.
