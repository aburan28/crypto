# RESULT: LEAD-NEW-info-theoretic-entropy (closure experiment)

## Outcome
- status: ran, exit code 0, wall ~2 s
- 50 curves tested across 10 primes (p=101..149)
- Closure: **NEGATIVE** (correlation below 0.1 threshold after normalization)

## Statistic vs preregistered prediction
Prediction: if information theory carries ECDLP information, then curves with low mutual information should have easier ECDLP.

Measured:
- Raw correlation (before normalization): 0.8581 (spurious, driven by sample-size confound)
- Normalized correlation (after controlling for number of points): **-0.0872**
- Mean mutual information (normalized): 0.7435
- Mean ECDLP difficulty: 13.77

## Reading
- The raw correlation of 0.8581 was **spurious**: both mutual information and ECDLP difficulty scale with the number of points on the curve. More points → higher mutual information (more data) AND higher ECDLP difficulty (larger group).
- After normalizing mutual information by log2(n) to remove the sample-size confound, the correlation drops to -0.0872, below the 0.1 threshold.
- This is a **negative closure**: the information-theoretic approach does not carry useful ECDLP information once the confounding variable is controlled for.

## Closure decision
**NEGATIVE closure**: the hypothesis is falsified. The mutual information between x and y coordinates does not correlate with ECDLP difficulty after controlling for the number of points.

## Bearing on the sub-sqrt(p) question
none: the information-theoretic approach does not provide a path to a sub-sqrt(p) algorithm.

## Standing
[pcc:unverified], single local toy run, no independent replay. The negative result is consistent with the general difficulty of prime-field ECDLP.
