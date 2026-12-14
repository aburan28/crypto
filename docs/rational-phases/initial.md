# Rational phase differences after #8231

For f(t)=χ(F(t)) e_p(G(t))/√p with rational F,G, the
inner product of rows a,b of the difference kernel uses

    ΔG = G(a/s) − G((a+1)/(s+1)) − G(b/s) + G((b+1)/(s+1))

and the multiplicative analogue for F. A finite nonzero pole
z outside {0,1} of G produces a pole at a/z, which is private
unless it coincides with another pole. Each collision with
a b-dependent pole gives an affine relation on a,b, and a
same-row collision is exceptional in a. At 1 the two poles
coincide but their leading coefficients differ by a multiple
of a^d−(a+1)^d. A polynomial part gives a pole at zero
with leading coefficient proportional to a^d−b^d. A pole at
0 alone gives a polynomial in s with possible leading-term
cancellation only if a^(−d)−(a+1)^(−d) agrees at a and b.
Check the small-degree restriction relative to characteristic.

For multiplicative phases, a divisor outside {0,1,infinity}
with valuation nonzero modulo the order of χ has the private
point argument. All other divisors reduce to Jacobi products
up to a constant and missing values. Use the mixed Weil bound
for remaining row correlations, then a Gram norm estimate.
Apply the seminorm triangle inequality of #8231 to mixtures.
