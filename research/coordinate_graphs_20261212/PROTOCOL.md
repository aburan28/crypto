# Polynomial graph comparison

Use finite input points on P-224, P-256, P-384, P-521 and secp256k1. We compare ordinary total degree after expansion over each base field, including the output variables. Count distinct nonzero terms in each equation and sum over equations. Report the largest equation support, the number of variables and the number of equations. Do not reduce by curve membership before counting. Include the inverse guard in every system. Publish a second view that includes the input curve equations. The output lies on the curve by the group law.

For addition use (iG, (i+1)G) and for doubling use iG for i from 1 to 4096. Require exact equality against OpenSSL, test wrong output coordinates and the denominator guard. Fixed inputs, no random streams or timing. [pcc:unverified]

After examining the first four forms, added affine_inline with the reciprocal substituted for the slope in the same formulas. This is a post hoc symbolic control. Repeat every check on the same fixtures.
