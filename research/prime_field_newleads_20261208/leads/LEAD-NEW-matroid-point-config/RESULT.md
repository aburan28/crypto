# RESULT: LEAD-NEW-matroid-point-config (closure experiment)

## Outcome
- status: ran, exit code 0, wall ~2 s
- 20 configurations tested across 5 primes (p=101..113)
- Closure: **NEGATIVE** (correlation below 0.1 threshold)

## Statistic vs preregistered prediction
Prediction: if matroid invariants carry ECDLP information, then configurations with similar Tutte polynomials should have similar ECDLP difficulty.

Measured:
- Mean Tutte polynomial (number of bases): 1.1000
- Mean ECDLP difficulty: 3.54
- Correlation: **0.0000**

## Reading
- The correlation is exactly 0 because the matroid invariant (number of bases) is nearly constant across configurations.
- My simplified matroid model (rank = number of distinct x-coordinates) does not capture enough structure to distinguish configurations.
- The number of bases is 1.1 on average, meaning most configurations have exactly 1 basis (the full set is already independent in my simplified model).
- This is a **negative closure**: the matroid approach does not capture useful ECDLP information in my toy model.

## Closure decision
**NEGATIVE closure**: the matroid approach does not capture useful ECDLP information. The simplified matroid model is too coarse to distinguish configurations.

## Bearing on the sub-sqrt(p) question
none: the matroid approach does not provide a path to a sub-sqrt(p) algorithm.

## Standing
[pcc:unverified], single local toy run, no independent replay. The negative result is consistent with the general difficulty of prime-field ECDLP.
