# Reduced search on the intermediate region

Use the rescaled equations of #8254 but multiply through by
1+t Σ p_i r_i² with p_i the normalized heavy masses. This makes
the heavy coefficients p_i and the light coefficients t p_i r_i².
For fixed scales every row is affine in p. For fixed r it is
also affine in t. The prior results allow restriction to

    t ≥ 0.01 (0.0625 for masks 1,2),
    t r_2² ≤ 1/7,    t r_1² ≤ 3/5,

using indices 0,1,2 and r_0=1. Seek a common nonnegative
combination of the six stationarity rows on a small triangle
of p values and a box of r values. For fixed r bounds and
fixed t endpoints check this combination at the mass vertices
with separate prices on the remaining constraints. Reusing
a simplex basis on the static cost polytope may speed this up.
A failing vertex returns a primal table whose residual cuts
the six-dimensional multiplier search. Accept only by separate
integer dual verification.
