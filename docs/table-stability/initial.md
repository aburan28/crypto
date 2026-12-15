# Uniform full-table stability after #8289

At fixed ε evaluate the #8289 moving dual at the optimal budget M.
A competitor passing at M+a has priced residual at most K a by the
circle denominator comparison of #8283. Retain the discarded square
slacks and the strict inactive margins in addition to the joint form.
Compute explicit lower bounds on the singleton and missing-label
coefficients, so omitted chart entries sum to O(a).

For each retained cell write N=1+t, W=Tz−Hq+JD and R=(T−P)/(2C).
An identity avoiding any lower bound on D is

    |q−2Tz/H|² = z m_i m_j W/(N J).

It follows from T=H² m_i m_j/(4NJ) and z=Nq²/(m_i m_j D).
Both sides vanish at a missing label. Combine it with C(z−R)²
and bound the displacement of 2TR/H from its center cell using
the existing affine enclosures. Check positivity of H after scale
transport, especially loop 55. Convert U to X at the end.

For sharpness, restrict to the retained support and use a nonzero
tangent annihilating the two layer normalizations and nine tight
tests. Taylor expansion gives quadratic budget loss along a linear
chart perturbation. For the leakage exponent add the singleton 03
with a compensating mass correction. Its isolated label costs only
linearly. Verify the chart slack and all inactive tests.
