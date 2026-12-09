# LEAD-NEW-model-theory-ominimal

## 1. Lead as recorded
- **id**: LEAD-NEW-model-theory-ominimal
- **family**: exotic (new)
- **disposition**: open_unexamined
- **title**: Model theory (o-minimality, stability theory) as a source of new structures for ECDLP
- **source**: devised 2026-12-08 by deep assessment of lead_sweep_20261110 coverage gaps

## 2. Hypothesis
Model theory studies the logical properties of mathematical structures. O-minimality and stability theory provide frameworks for understanding the complexity of definable sets.

Hypothesis: The model-theoretic properties of the elliptic curve group (as a definable set in some structure) might provide new invariants that correlate with the discrete logarithm problem. Specifically, the o-minimal rank or stability-theoretic rank might encode information about the group structure.

## 3. Preregistered prediction and falsification criterion
- **Statistic**: For a toy curve, compute the model-theoretic rank and measure whether it correlates with ECDLP difficulty.
- **Prediction**: If model theory carries ECDLP information, then curves with similar model-theoretic rank should have similar ECDLP difficulty.
- **Falsified if**: No correlation between model-theoretic rank and ECDLP difficulty across a sample of curves.
- **Positive control**: A curve with known special structure should have different model-theoretic rank than a generic curve.

## 4. Method
1. Compute model-theoretic rank for a sample of elliptic curves (using o-minimality or stability theory).
2. Measure correlation between model-theoretic rank and ECDLP difficulty.
3. Compare against null hypothesis (random pairing).

Cost: a few hours of implementation + computation, < 1 GB RAM, single core.

## 5. Classification
runnable_local. Model-theoretic computation is feasible for small curves.

## 6. Closure conditions
- **Close positive**: If a correlation exists and can be exploited for a faster algorithm.
- **Close negative**: If no correlation exists across a representative sample.
- **Close obstructed**: If model-theoretic computation is infeasible at cryptographic sizes.

## 7. Novelty assessment
Not in the current 189-lead set. Model theory has not been applied to ECDLP in the repository's coverage.
