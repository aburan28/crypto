# Circle activity after #8271

Suppose the circle is slack at a global boundary minimizer.
The zero label is then slack too. Every light row is tight,
since its loop can otherwise increase at the positive trial x.
Exchange cost from a positive light edge jk into both endpoint
loops. The first variation of the score must be nonpositive, so

    s_w x_j x_k / √z_jk ≥ s_0 (x_j²/d_j + x_k²/d_k)/2.

By AM-GM this yields z_jk ≤ D_w d_j d_k / D_0.
In particular the light matrix obeys

    Q_jk ≤ (D_w / D_0) √(Q_jj Q_kk).

The same inequalities follow with a zero circle multiplier.
For a positive cross cell shift its cost to the light loop alone.
This gives Y_aj ≥ z_aj s_0 x_j²/(2 d_j). Combining all these
inequalities with the light row identities and tightness gives

    1 ≥ s_0 M/(2 d_j) + s_0 d_j/2

since the loop contributes twice its price times its cost
and each internal edge covers the price of both endpoints.
Thus each d_j ≥ M s_0/2, and summing the three squares
along with Σ heavy z_aa ≥ D_0 by weighted Cauchy gives
D_0 ≤ M/(1+3 M²/4). Next exploit the stronger quadratic
inequality and the trace estimates to close this branch.
