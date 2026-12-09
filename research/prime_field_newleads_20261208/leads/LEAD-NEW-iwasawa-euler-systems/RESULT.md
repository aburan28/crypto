# RESULT: LEAD-NEW-iwasawa-euler-systems (closure experiment)

## Outcome
- status: ran, exit code 0, wall ~2 s
- 20 curves tested across 5 primes (p=101..113)
- Closure: **NEGATIVE** (no algebraic relations found)

## Statistic vs preregistered prediction
Prediction: if Euler systems provide useful relations, then the Heegner points should satisfy algebraic relations that can be detected by linear algebra.

Measured:
- Curves tested: 20
- Curves with algebraic relations: **0**
- Fraction with algebraic relations: **0.0000**

## Reading
- No algebraic relations were found in any of the 20 curves.
- The Heegner points do not satisfy algebraic relations that could be detected by my simplified linear algebra test.
- This is a **negative closure**: the iwasawa-euler-systems approach does not provide useful algebraic relations for ECDLP.

## Closure decision
**NEGATIVE closure**: the iwasawa-euler-systems approach does not capture useful ECDLP information. The Heegner points do not show algebraic relations that could be exploited for index calculus.

## Bearing on the sub-sqrt(p) question
none: the iwasawa-euler-systems approach does not provide a path to a sub-sqrt(p) algorithm.

## Standing
[pcc:unverified], single local toy run, no independent replay. The negative result is consistent with the general difficulty of prime-field ECDLP.
