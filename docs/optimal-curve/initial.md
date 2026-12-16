# From a single crossing to the optimized curve

Parametrize the 32 equations of #8286 by τ, replacing its unknown
scale coordinate by budget M. Use the regular scale equation
λ=τ² S, with S the explicit matched derivative. There is no
division by τ at zero. The target chart scale along the root is
ε(τ)=τ/(1−τ y*). Bound ε', M' and M'' via implicit differentiation.
For the endpoint compare the continuation with the #8286 enclosure
by inclusion in the same uniqueness tube.

For a competitor at fixed ε, t−τ=d satisfies the exact identity

    d=τ t (y*−y).

Thus |d|≤τ ε, and the varying premium λ−κd stays positive for
τ>0 if S>κ y*/(1−τ y*). This avoids an interval division by zero.
The scale quadratic term has coefficient (κ+τ S)/(t τ),
uniformly bounded below using the upper scale endpoint. At zero
use the reduced fixed-scale bound alone.

To avoid wide interval dependency in the 72 forms, obtain
enclosures via a first-order predictor in τ with interval Newton
correction. Evaluate the homogeneous coefficients on a normalized
basis, using the root identity T=P+2C z and matching exactly
before introducing intervals. If vertex combinatorics change,
include all potentially valid vertices with their defining mass
ratios instead of assuming there are always 72.
