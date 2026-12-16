# Positive excess after #8292

Eliminate eight binding residuals and both normalizations with the
rank-ten minor, retaining the first eight residuals as coordinates
s ≤ 0. Use tangent coordinates t for the remaining ten dimensions.
For the shared label write o24=bρ and o35=(1−b)ρ. Its cost is
analytic in (ρ,b) right through zero, uniformly on 0≤b≤1.

Let R be the remaining circle residual times its frozen price.
At the origin R_s=−p, R_a=−D, R_tt=H restricted to the tangent.
Each singleton mass derivative exceeds .8 and R_ρ=k(b)>0.
Thus minimizing R for given omitted mass eliminates all s and,
near the winning split, transfers every singleton to the pair.
Minimize over t by strict convexity. Divide the resulting b
derivative by ρ before applying the implicit function theorem.
Solve R=0 for ρ(a) with slope D/k. Differentiate twice for the
quadratic coefficient.

For entry error instead hold signed displacement d of 66 fixed.
P_66,66>0 makes d an admissible tangent coordinate. Minimize R
over the other nine tangent variables. Derivatives in s and
new masses retain their signs at fixed d because R_t vanishes
at the origin. This excludes leakage exactly. For reduced R use

    R = −D a + d²/(2P) + U a d + V d³ + O((a+d²)²).

Substitute d=±C√a+J a to get J=−P(U+V C²) for both branches.
Compute U+V C² via one constrained tangent and an acceleration
solving the eight tests plus normalizations at fixed d, using
the vanishing of first derivatives to avoid third-order solves.
