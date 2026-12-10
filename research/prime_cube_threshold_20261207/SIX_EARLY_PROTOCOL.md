# Early target-pivot holdout

Post-hoc replay of earlier panels found that the target column sometimes
becomes a pivot before every base-log column does. The candidate stops at the
first such pivot and verifies the recovered target scalar; the control waits
for full rank. Both run the same factor base, permutation, residual stream,
and single-witness locator. The previous observations motivate this frozen
test and are not part of its holdout.

Use fresh seeds 20261601 through 20261610 on each of p=2147483647, B=70 and
p=17179869143, B=100; alternate process order by seed. Run all 40 processes,
charging table setup, relation collection, target solve, verification and
memory. Retain each 5000-query/60-second internal limit, 90-second outer
limit, and 1-GB address-space cap. Always report failures and both arms,
even if the candidate finds no early pivots. Same-point negation-folded
BSGS and three Brent attempts are also retained; Brent is not an optimized
negation-map rho.

Primary prediction: at least one candidate solves at a lower rank than the
control's B+1 on this holdout, with independently verified target scalar.
Report per-case query savings, probes, cold wall time, maximum RSS, paired
candidate/control ratios and BSGS ratios; do not claim an exponent change.
Independently replay each residual and witness, rank and target scalar, and
check paired transcripts agree up to the candidate stop. Host contention
makes timing exploratory.
