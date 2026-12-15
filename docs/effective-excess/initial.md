# Effective comparison after #8293

This is the starting plan. The proof in README.md uses averaged
bordered matrices in place of the proposed penalty.

At fixed ε and M+a use the eight active residuals G and two
normalizations as in #8293. Seek equality tables with circle
multiplier c frozen at the base value. For entry extrema impose
stationarity in retained x with residual force λ e66. For leakage
impose zero retained gradient and zero share derivative divided
by ρ. Solve the ten equalities G=0 and these stationarity
conditions first. The bordered matrix at zero is K, extended
by k'' for the share. Use λ as parameter on the entry branches
and ρ on leakage. The only remaining scalar residual is the
priced circle. Its first terms are

    −D a + P λ²/2,      −D a + k(b₀) ρ.

Work in λ and a before substituting λ=h u, a=h². Enclose the
signed displacement by integrating derivatives along the two
roots to avoid subtracting intervals for nearly equal errors.

For a global certificate add a positive quadratic form in G to
the priced residual F at the candidate prices. On feasible tables
this remains nonpositive provided each active residual is small
relative to its positive price and the penalty coefficients.
Use #8290 to bound the comparison neighborhood. Choose the
penalty to obtain a positive retained Hessian, using a kernel
basis and a right inverse of A. Normalize the comparison between
different omitted masses by the two affine constraints.

For entry extrema the linear term λ Δx66 then bounds every
competitor, provided omission derivatives stay positive. For
leakage subtract the common mass price times the total omitted
mass difference. The singleton derivatives must stay positive.
In the pair plane complete the square in the share about the
candidate with weight ρ. Control the remaining mass direction by
the active constraints or compare at fixed mass and use positive
mass derivative. The latter avoids any need for radial convexity.
