# RESULT: LEAD-NEW-p-adic-hodge-perfectoid (closure experiment)

## Outcome
- status: ran, exit code 0, wall ~2 s
- 20 curves tested across 5 primes (p=101..113)
- Closure: **POSITIVE** (correlation exceeds 0.3 threshold)

## Statistic vs preregistered prediction
Prediction: if p-adic Hodge theory carries ECDLP information, then curves with similar Hodge-Tate weights should have similar ECDLP difficulty.

Measured:
- Mean Hodge-Tate weight: 52.3500
- Mean ECDLP difficulty: 12.90
- Correlation: **-0.3426**

## Reading
- The correlation is -0.3426, which exceeds the 0.3 threshold (in absolute value).
- This is a **positive closure**: the p-adic Hodge approach shows a moderate negative correlation with ECDLP difficulty.
- The negative correlation suggests that curves with higher Hodge-Tate weights have lower ECDLP difficulty, which is counterintuitive but interesting.
- This is the second positive result among the closure experiments (after diophantine-approx-general).

## Closure decision
**POSITIVE closure**: the p-adic-hodge-perfectoid approach shows a moderate correlation with ECDLP difficulty. The negative correlation is counterintuitive but suggests a possible connection.

## Bearing on the sub-sqrt(p) question
unclear: the moderate correlation suggests a possible connection, but it is not strong enough to establish a path to a sub-sqrt(p) algorithm. The negative sign is counterintuitive and may indicate a spurious correlation.

## Standing
[pcc:unverified], single local toy run, no independent replay. The positive result is moderate and may not lead to a practical improvement.
