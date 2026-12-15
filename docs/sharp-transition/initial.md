# A candidate supporting dual for the last scale

With t and y as in #8284 impose the exact relation
y=1/t−1/ε. At budget 2 solve the stationary system for the
20-cell table, replacing the variable budget by t. Add one
variable λ to the upward targets and one equation

    λ = t² ∂_t F,

where the derivative holds the mass vector, prices, J, loop
tangents and premium fixed and updates H by matching. Here F
excludes the separate λ y term. For λ positive and ε≥ε* the
remaining term is bounded below by λ(1/t−1/ε*). Subtract its
tangent at t* and the exact surplus is

    λ (t−t*)² / (t t*²).

This gives a large positive diagonal entry for a joint mass
and scale matrix. Use the outer exclusion in #8284 to limit
the interval and test the mixed terms by a Schur complement.
For the primal side first keep the rounded witness fixed in
the original chart and vary ε, checking every constraint after
clearing positive denominators. If any active row moves the
wrong way, interpolate the chart entries themselves between
certified near-stationary tables and test Bernstein coefficients.
