# LEAD-NEW-info-theoretic-entropy

## 1. Lead as recorded
- **id**: LEAD-NEW-info-theoretic-entropy
- **family**: exotic (new)
- **disposition**: open_unexamined
- **title**: Information-theoretic entropy methods as a source of new bounds for ECDLP
- **source**: devised 2026-12-08 by deep assessment of lead_sweep_20261110 coverage gaps

## 2. Hypothesis
Information theory provides bounds on the difficulty of computational problems via entropy and mutual information. For ECDLP, the entropy of the discrete logarithm might be related to the entropy of the point distribution.

Hypothesis: The mutual information between the x-coordinate and y-coordinate of a point might encode information about the discrete logarithm. Specifically, if the mutual information is low, the discrete logarithm might be easier to compute.

## 3. Preregistered prediction and falsification criterion
- **Statistic**: For a toy curve, compute the mutual information between x and y coordinates and measure whether it correlates with ECDLP difficulty.
- **Prediction**: If information theory carries ECDLP information, then curves with low mutual information should have easier ECDLP.
- **Falsified if**: No correlation between mutual information and ECDLP difficulty across a sample of curves.
- **Positive control**: A curve with known weak structure should have different mutual information than a generic curve.

## 4. Method
1. Compute mutual information between x and y coordinates for a sample of elliptic curves.
2. Measure correlation between mutual information and ECDLP difficulty.
3. Compare against null hypothesis (random pairing).

Cost: a few hours of implementation + computation, < 1 GB RAM, single core.

## 5. Classification
runnable_local. Information-theoretic computation is feasible for small curves.

## 6. Closure conditions
- **Close positive**: If a correlation exists and can be exploited for a faster algorithm.
- **Close negative**: If no correlation exists across a representative sample.
- **Close obstructed**: If information-theoretic computation is infeasible at cryptographic sizes.

## 7. Novelty assessment
Not in the current 189-lead set. Information-theoretic methods have not been applied to ECDLP in the repository's coverage.
