# Conditional matched benchmark protocol

This protocol is frozen for any successor that supplies a nonredundant zero-dimensional construction. It was not executed for the current structurally redundant proposal.

Use three sizes and three nonsingular, full-prime-order curves per size:

| p | b values | N values |
|---:|:--|:--|
| 127 | 5, 23, 57 | 127, 127, 109 |
| 769 | 4, 9, 45 | 739, 719, 809 |
| 12289 | 15, 21, 28 | 12329, 12491, 12373 |

The curve is always `y^2=x^3-3x+b`. Re-enumerate the curve order and verify primality in the runner. Freeze one factor base per curve before target sampling. Use schedule-independent named streams for factor-base selection, targets, blind slices, and retries.

Run on every identical target:

1. fastest of chained and balanced projective S3;
2. an adapted prime-field direct function-first arm;
3. degree-one internal divisors;
4. degree-two without explicit minors;
5. degree-two with explicit minors.

Use one F4 build, grevlex, an identical variable-order policy, one worker, fixed CPU affinity, a one-million-nonzero cap, and the same per-target timeout. A timeout costs the full limit. Retain setup, all attempts, retries, witness recovery, verification, peak RSS, actual maximum degree, each Macaulay `(rows,columns,nonzeros)`, field-operation counters, solver stop reason, and raw failures.

Pilot with eight planted and eight unplanted targets per cell. Confirm with at least 32 independent targets per curve, alternating arm order. Replay every relation with signed curve arithmetic. Normalize and reject duplicate, sign-duplicate, zero, boundary-only, and target-free tautological rows. Compute incremental rank modulo `N`, including target and factor-base coefficients.

Total cost per independent relation is total setup plus every attempted solve, retry, recovery, and verification divided by incremental rank. Pass only if the upper paired confidence bound for `lead_cost / fastest_baseline_cost` is below `0.8` at all three sizes with no censoring or adverse fitted trend. Only then verify the exact S59 subgroup and project its matrix/RSS into the S59 envelope before attempting S59.
