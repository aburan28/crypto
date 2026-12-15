# Convex light completion at fixed heavy data

Fix h and the entire heavy table X. Use the three light loop
roots d_j, three light edge costs z_jk and twelve cross costs
z_aj as nonnegative variables. For a fixed nonnegative unit x
maximize xᵀKx with K from #8270. The Q term is linear in d
and a nonnegative combination of square roots of edge costs.
The Gram contribution expands into linear terms and positive
multiples of geometric means of cross costs. Hence this objective
is concave, even at zero.

All row and label bounds are convex. The circle summands are
quadratic over a positive concave denominator because each
energy is a sum of squares and possibly one fourth power.
The denominator stays at least 1/2 under the row bounds.
A lifted formulation uses rotated second-order cones for all
products, squares and perspective terms.

Maximizing the resulting value over the nonnegative unit sphere
in x is exactly the spectral test of #8270. The outer search
remains nonconvex. For feasibility it suffices to use x_j² at
least 3/53 at the corner and 1/126 at the other sites, since
scaling K to Perron root one preserves the top vector.

Next derive dual bounds valid under zero capacities by a limiting
argument. At a maximum, mixing with a strictly feasible completion
can improve a missing edge at order √t against losses of order t.
Check which label capacities and cross supports can be forced by
this argument, and when heavy constraints alone prevent strictness.
