# From returns to arbitrary rectangles

For arbitrary unit f and weights u,v of masses at most X, expand
u^t T_f v off the diagonal using the two ratio coordinates. Each
normalized character transform P_u/√(qX) is capped by √(X/q).
Thus #8238 controls sparse deletions from f even without any
initial pointwise bound on f. Keep the diagonal separately.

With b the remaining vector, put n=T_b^t u and v'=v n. Cauchy
gives u^t T_b v' ≥ (u^t T_b v)^2 / Σv. Every quotient count for
u and v' is bounded by that for u and n by positivity. The latter
has controlled energy by the cutoff and Parseval as in #8239.
Apply #8239 (5). At critical mass lift the forced return overlap
to all positive iterates, retaining a weight supported inside v.
