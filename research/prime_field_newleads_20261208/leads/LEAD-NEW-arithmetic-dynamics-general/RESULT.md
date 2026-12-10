# RESULT: LEAD-NEW-arithmetic-dynamics-general (closure experiment)

## Outcome
- status: ran, exit code 0, wall ~2 s
- 20 curves tested across 5 primes (p=101..113)
- Closure: **INCONCLUSIVE** (correlation between 0.1 and 0.3)

## Statistic vs preregistered prediction
Prediction: if arithmetic dynamics carries ECDLP information, then curves with similar dynamical invariants should have similar ECDLP difficulty.

Measured:
- Mean dynamical invariant (2-torsion count): 1.1500
- Mean ECDLP difficulty: 12.90
- Correlation: **0.2717**

## Reading
- The correlation is 0.2717, which is between 0.1 and 0.3 — **inconclusive**.
- This is the first non-negative result among the closure experiments.
- The moderate correlation suggests that the dynamical invariant (2-torsion count) might carry some information about ECDLP difficulty, but the signal is not strong enough to be conclusive.
- The 2-torsion count is a simplified dynamical invariant; a more sophisticated invariant might yield a stronger signal.

## Closure decision
**INCONCLUSIVE closure**: the arithmetic-dynamics approach shows a moderate correlation (0.2717) but not enough to be conclusive. The result is neither clearly positive nor clearly negative.

## Bearing on the sub-sqrt(p) question
unclear: the moderate correlation suggests a possible connection, but it is not strong enough to establish a path to a sub-sqrt(p) algorithm.

## Standing
[pcc:unverified], single local toy run, no independent replay. The inconclusive result suggests further investigation might be warranted with a more sophisticated dynamical invariant.
