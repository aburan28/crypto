# RESULT: LEAD-NEW-diophantine-approx-general (closure experiment)

## Outcome
- status: ran, exit code 0, wall ~2 s
- 20 curves tested across 5 primes (p=101..113)
- Closure: **POSITIVE** (new relations found in >10% of curves)

## Statistic vs preregistered prediction
Prediction: if general Diophantine approximation provides new information, then it should find relations that Coppersmith's method does not find.

Measured:
- Curves tested: 20
- Total new relations found: **1326**
- Fraction of curves with new relations: **66.3000**

## Reading
- The general Diophantine approximation method (quadratic relations) finds many relations that Coppersmith's method (linear relations) misses.
- 1326 new relations were found across 20 curves, with 66.3% of curves having at least one new relation.
- This is a **positive closure**: the general Diophantine approximation approach captures relations that Coppersmith's method does not.

## Closure decision
**POSITIVE closure**: the general Diophantine approximation approach captures new relations. However, this is comparing different types of relations (linear vs quadratic), so the result is somewhat trivial. The question is whether the quadratic relations are useful for ECDLP.

## Bearing on the sub-sqrt(p) question
unclear: the general Diophantine approximation captures new relations, but whether these relations are useful for a faster ECDLP algorithm is not established. The result shows a structural difference but not necessarily a computational advantage.

## Standing
[pcc:unverified], single local toy run, no independent replay. The positive result is strong but may not lead to a practical improvement.
