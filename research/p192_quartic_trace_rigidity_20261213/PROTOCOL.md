# Frozen proof checks

Base 9e1880ac6b20b6f2828fd1771bbddb896bb898aa. Use only the archived
published inputs at #7702 (9f6534992b6ac61c4855916848c33c189d390259)
and #8056 (7ab753a30fd330b4305d16c89b462ced71896adc including its own
pin b60f6d4fe49d709f153460eda03435d6127140da). Reproduce the hashes,
check private witnesses after signing, and exhibit a primitive integral
kernel basis by eliminating the component graph. Compare with a loss of
private witnesses and with the matched triangles. Recheck the actual
backmap composition and projective reference using the published native
identities. A point panel alone cannot certify an endomorphism.

For the theorem use y³=x⁴−1, (u,v)=(y,x²), the point O at infinity and
P_a=(a,0), a⁴=1. Predict that principal remainders supported there have
all finite coefficients congruent modulo three. Their signed image
coefficient is divisible by three and need not vanish. Freeze fields
13, 37, 61, all four a and c=1,2. Check these polynomial identities
with no selection or randomness, including nonsplit residuals.

* Shared products (x−a)(y−c) versus y−c.
* For k=1,2 put A=x−a+c y^(3−k), B=y^k+c (x⁴−1)/(x−a).
  Compare B with A in degree three. Predict signed coefficient −3a²
  interpreting a² as a sign. Taking the difference for a and −a
  should kill the signed image while preserving a formal difference.
  Comparing opposite signs should double its magnitude.

Check by exact restrictions, valuations, Riemann–Roch spaces and elliptic
arithmetic. Change a sign, a multiplicity and a residual to check sensitivity.
Record any contradiction before changing a prediction. No new sampling,
section search, parameter tuning or extension of a P-192 schedule.
Report wall time, CPU and maximum RSS as replay diagnostics only.

## Follow-up after the first proof checks

An alternative explanation is that one member of every unequal pair
has to contain the line at infinity. Fix A=(x−1)(x²+1)+(x+1)y²,
B=y³+(x²+1)(y+2x+2), both homogenized to degree three. On the same
three fields predict two smooth cubics, common moving degree five
with y=−(x+1)², and signed coefficient −3. Reflection in x gives a
matched pair with identical image. This is an algebraic check of one
explicit identity, with no search.
