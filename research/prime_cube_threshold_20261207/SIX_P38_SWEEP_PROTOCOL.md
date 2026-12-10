# Larger-field base-size and memory sweep

Use the exact permuted one-target solver from the preceding holdout at
p=274877906899 (approximately 2^38). Freeze B in {80,120,160,180} and two new
target seeds 20261581 and 20261582; reverse size order between targets. This
is an exploratory B-policy and memory screen, not a scaling exponent or a
security result. Compare each B to B80 on the same public target.

Every arm charges factor-base and triple-table construction, permutation,
target-dependent relation attempts including misses, rank and scalar
verification. The process also executes same-target BSGS and three Brent
attempts before the IC arm. Keep the existing 5000-query/60-second relation,
90-second outer and 1-GB address-space caps; collect peak RSS and preserve all
timeouts, allocation errors, incomplete ranks and other failures. Candidate
table construction can exceed the cap; such a failure is not a security claim.

Prediction: at least one larger base cuts cold wall relative to B80 by
reducing failed scans, while storage increases sharply. Independently replay
every retained residual, witness, rank transition and recovered scalar; do
not substitute partial or failed runs for completed data. The comparison is
shared-host and Brent is not the strongest negation-map rho.
