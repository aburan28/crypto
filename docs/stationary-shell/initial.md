# Recenter the certificate of #8279

Use the twenty positive unordered reference cells as variables.
Compute both marginal groups and all label sums from them.
Impose two normalizations, rows 0 through 4 and 6, both axial
label bounds and the homogenized circle at equality. These are
eleven scalar constraints. At fixed budget use eight row and
label prices, a circle price g, and two normalization multipliers.
Fix g to the reference value to remove scaling. Stationarity
with respect to the twenty cells gives 31 equations for the
twenty cells, the budget and ten free multipliers.

At a root, the exact dual tangent on a positive cell is given by
J=B(q/L)²/(m_i m_j) and H=B(q/L)/(m_i m_j). Recover the seven
potentials from loop coefficients. Cell stationarity should
give exact coefficient matching because each marginal group is
a linear row map, with the same normalization multiplier within
each group. Marginal stationarity then cancels the linear term
of the transported dual on both normalized planes. Complementary
slackness gives zero constant. Verify these identities symbolically
before bounding the curvature and remainder over a root enclosure.

A positive quadratic lower bound up to radius .00007 about
the root could cover the whole reference core of radius .00004.
At identical marginals use equality in the circle and perspective
tangents to recover costs, label sums and the full table. Check
the inactive cells by strict tangent slack to allow support changes.
