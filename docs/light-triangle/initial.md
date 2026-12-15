# Arbitrary ratios opposite a uniform face

Write the four masses on 000,001,010,011 as one before normalization.
Write the other three as s times 1,u²,v² in some order, 0≤u,v≤1.
The swap of the low bits leaves two choices for the largest light
mass, at 100 or 101. The layer bit is even on every quadruple.
Multiply the stationarity row at a light vertex by its own square
root ratio (one, u or v). Thus s has exponent zero or one and
the remaining coefficients are nonnegative polynomials in u,v.

For endpoint interpolation use e_u=s Δu²/4 and e_v=s Δv²/4.
At ordinary rows subtract e_u+e_v on the left. For the u row
subtract U(3e_u+e_v) where U is the upper endpoint and exchange
u,v for the last row. This gives two three-dimensional boxes.
One set of multipliers found on s=0 may certify a whole interval
in s. If the largest light mass is at most one, start by testing
the far endpoint one, then split s as needed.

On the boundary inspect u or v near .52 and .75, allowing the
other ratio to depart from one. The full dyadic test in #8260
should be rerun with new denominator accounting for two square
root parameters. An LP relaxation alone cannot certify existence.
