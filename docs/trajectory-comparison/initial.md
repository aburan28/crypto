# Separate endpoint bounds after #8301

Let b_i bound the displacement of competitor cell i in units
of h from the last energy pass. For a signed trajectory let
c_i bound its displacement in the same units by integration
of the force velocity. Use the bootstrap enclosure initially.
For the omitted trajectory use the inverse row norms on just
the first 28 rows to bound the r velocities.

In the two-endpoint preconditioned comparison let V_i and W_i
be the preconditioned Hessian and gradient derivative blocks.
The residual contribution for coordinate i is bounded by

    h c_i |2V_i/3 + W_i/2| + h b_i |V_i/3 + W_i/2|.

Evaluate derivatives along the segment with coordinate radii
h max(b_i,c_i). Separate the two candidate families in price
space too. For signed candidates control the shared price
motion via the force velocity. The Hessian is affine in the
prices, so its change uses one common scalar displacement
times a velocity average, with no quadratic price remainder.
For the inverse needed to construct the trajectories take
both endpoints equal, using c_i on both sides. This separates
the continuation bootstrap from the competitor comparison.

First measure the three inverse bounds at h=4e-5. Verify
the global energy localization independently at that scale
before using its b_i in the competitor estimate.
