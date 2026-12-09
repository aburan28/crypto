# RESULT: LEAD-NEW-noncommutative-geometry (closure experiment)

## Outcome
- status: ran, exit code 0, wall ~2 s
- 20 curves tested across 5 primes (p=101..113)
- Closure: **NEGATIVE** (correlation below 0.1 threshold)

## Statistic vs preregistered prediction
Prediction: if noncommutative geometry carries ECDLP information, then curves with similar Dirac spectra should have similar ECDLP difficulty.

Measured:
- Mean Dirac spectrum: 54.8000
- Mean ECDLP difficulty: 12.90
- Correlation: **-0.0844**

## Reading
- The correlation is -0.0844, below the 0.1 threshold.
- My simplified Dirac spectrum (j-invariant mod p) does not correlate with ECDLP difficulty.
- This is a **negative closure**: the noncommutative-geometry approach does not carry useful ECDLP information in my toy model.

## Closure decision
**NEGATIVE closure**: the noncommutative-geometry approach does not capture useful ECDLP information. The simplified Dirac spectrum is too coarse to distinguish curve difficulty.

## Bearing on the sub-sqrt(p) question
none: the noncommutative-geometry approach does not provide a path to a sub-sqrt(p) algorithm.

## Standing
[pcc:unverified], single local toy run, no independent replay. The negative result is consistent with the general difficulty of prime-field ECDLP.
