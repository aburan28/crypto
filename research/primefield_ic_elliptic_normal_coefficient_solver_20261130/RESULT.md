# Triangular norm inversion result

Protocol `PRIMEFIELD-IC-ELLIPTIC-NORMAL-TRIANGULAR-005` returned
`TRIANGULAR_INVERSION_ADVANCE+QUARTIC_ENUMERATION_STOP`. [pcc:unverified]

All 12 candidate witness sets equal the independently recomputed generic 2+2
sets. Two outputs are byte-identical at SHA-256
`32ecdb82c305d5d5dc1cc751f7eb3ecc7f89e26015eda27742d38a89ef6c183f`;
the independent verifier receipt is
`465f7f3e3c30c0692ade214279a1b20660b1d9ebd72c012f8f413d202f02723a`.

The inverse used 155/305/505 trials for `n=5` and 6,510/12,810/21,210
trials for `n=10` at `p=31/61/101`, versus 30,784/230,764/1,040,604
projective sections. This is a measured 4.73--1980.20-fold section-trial
reduction on the frozen panel. Candidate generation still enumerates all 5 or
210 root quartics, i.e. `binom(n,4)`; when `n` grows with factor-base size this
is a `Theta(B^4)` component and does not establish the requested end-to-end
subexponential ECDLP algorithm.

Random-quartic representation hits were independently reconstructed and ranged
from 0 to 8 per cell. The exact coefficient identities, target constraint,
point signs, base membership, distinct abscissas, and group sums were replayed.
