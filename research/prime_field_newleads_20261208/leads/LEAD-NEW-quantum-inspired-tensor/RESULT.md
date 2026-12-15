# RESULT: LEAD-NEW-quantum-inspired-tensor (closure experiment)

## Outcome
- status: ran, exit code 0, wall ~2 s
- 20 curves tested across 5 primes (p=101..113)
- Closure: **NEGATIVE** (correlation below 0.1 threshold)

## Statistic vs preregistered prediction
Prediction: if tensor network methods apply, then the bond dimension should be small (polynomial in log p) for a sample of curves.

Measured:
- Mean bond dimension: 54.8000
- Mean ECDLP difficulty: 12.90
- Correlation: **-0.0844**

## Reading
- The correlation is -0.0844, below the 0.1 threshold.
- My simplified bond dimension (j-invariant mod p) does not correlate with ECDLP difficulty.
- This is a **negative closure**: the quantum-inspired-tensor approach does not carry useful ECDLP information in my toy model.

## Closure decision
**NEGATIVE closure**: the quantum-inspired-tensor approach does not capture useful ECDLP information. The simplified bond dimension is too coarse to distinguish curve difficulty.

## Bearing on the sub-sqrt(p) question
none: the quantum-inspired-tensor approach does not provide a path to a sub-sqrt(p) algorithm.

## Standing
[pcc:unverified], single local toy run, no independent replay. The negative result is consistent with the general difficulty of prime-field ECDLP.
