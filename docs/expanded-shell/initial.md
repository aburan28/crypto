# Expanding the region after #8282

The old bound subtracts 21s from a quadratic coefficient .007.
At .0031 the tolerated loss coefficient is only 2.25. Preserve
the signs of all cubic terms before bounding any of them.

For a fixed direction write T−P−2R*C=sD+s²E(s), R* the
root cost. Write C=C₀+sU(s). The exact contribution of the
perspective square beyond its quadratic term, divided by s³, is

    [2D E(s)+s E(s)²−D² U(s)/C₀]/(4C).

Combine the constant part with the cubic changes of R*(T−P)
and −(R*)² C and the loop and price terms. Bound the resulting
homogeneous cubic by polarizing it on triples of vertices of
the normalized direction polytope. An alternative is a matrix
linear in one direction, leaving the other two slots equal.
Test that matrix together with the quadratic form at each vertex
using interval LDL. This retains direction-dependent curvature.

For the ε gain use the identical method on the first mass
variation of each of the 15 pair differences. The residual
interval then needs only second-order mass bounds. Check the
unpriced labels again at the larger radius.
