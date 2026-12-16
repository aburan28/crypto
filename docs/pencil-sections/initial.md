# Local pencil budgets after #8226

For a heaviest point the star requirement in #8226 §5 is
local. To bound residual mass through p, every previously
extracted star with center different from p contributes at most
ONE plane type (mass ≤1/n). Greedy stars have distinct centers.
This costs R/n, small for R≤b^(2c−1) and n around b^(1+c)
when c<1. For the star centered at p of mass m it suffices
to refine its rank-three wedge group to partial-query mass
q, without dividing q by the number of stars. Cost O(1+(m/q)²)
categories. For q=M_R/R the sum is O(R²), even deterministically.
Ensure nesting by q nonincreasing or dyadic rounding.

Point groups present a different issue. In original space,
a rank-three extracted point group P intersects a query plane
D=A+y of rank three in at most one point unless D=P or the
intersection is a projective line. Single points across R
groups cost ≤R/n. In the line case A meets P in a point or
lies in P. For fixed A,y all the lines of intersection are
in D. Look for a weighted bound when many such lines carry
a large combined mass, varying A and y. A heavy group has
mass m and the rich lines in it form the expensive part.
For a heaviest plane A, the same issue occurs on both point
roles but their query planes agree on actual hits.
