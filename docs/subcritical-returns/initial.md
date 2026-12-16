# Lifting truncated correlations back into positive tests

Use the sparse restriction theorem of #8238 with adjustable K.
Truncate f only in z,w, leaving the row factor f(r) untouched.
For the truncated vector b this gives the centered Fourier
transform of n=T_b^t a⁻ at distance O(K^(−1/80)) from g after
normalization by √(qx). Thus a large return forces
(a⁻)^t T_b m large by Parseval, retaining both nonnegative
weights and b flat. Smooth those weights by T_b in both
directions as in #8235. The weighted sixth trace moment
should then give an upper bound for retention in terms of
x³/p² and the truncation error. For x below √p first use
the pointwise Jacobi bound on m away from the trivial character.
