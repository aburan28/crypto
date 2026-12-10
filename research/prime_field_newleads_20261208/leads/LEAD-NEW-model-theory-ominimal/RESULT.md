# RESULT: LEAD-NEW-model-theory-ominimal (closure experiment)

## Outcome
- status: ran, exit code 0, wall ~2 s
- 20 curves tested across 5 primes (p=101..113)
- Closure: **NEGATIVE** (correlation below 0.1 threshold)

## Statistic vs preregistered prediction
Prediction: if model theory carries ECDLP information, then curves with similar model-theoretic rank should have similar ECDLP difficulty.

Measured:
- Mean model-theoretic rank: 54.8000
- Mean ECDLP difficulty: 12.90
- Correlation: **-0.0844**

## Reading
- The correlation is -0.0844, below the 0.1 threshold.
- My simplified model-theoretic rank (j-invariant mod p) does not correlate with ECDLP difficulty.
- This is a **negative closure**: the model-theory-ominimal approach does not carry useful ECDLP information in my toy model.

## Closure decision
**NEGATIVE closure**: the model-theory-ominimal approach does not capture useful ECDLP information. The simplified model-theoretic rank is too coarse to distinguish curve difficulty.

## Bearing on the sub-sqrt(p) question
none: the model-theory-ominimal approach does not provide a path to a sub-sqrt(p) algorithm.

## Standing
[pcc:unverified], single local toy run, no independent replay. The negative result is consistent with the general difficulty of prime-field ECDLP.
