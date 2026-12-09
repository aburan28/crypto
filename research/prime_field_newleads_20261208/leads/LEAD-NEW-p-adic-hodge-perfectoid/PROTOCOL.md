# LEAD-NEW-p-adic-hodge-perfectoid

## 1. Lead as recorded
- **id**: LEAD-NEW-p-adic-hodge-perfectoid
- **family**: exotic (new)
- **disposition**: open_unexamined
- **title**: p-adic Hodge theory and perfectoid spaces as sources of new structures for ECDLP
- **source**: devised 2026-12-08 by deep assessment of lead_sweep_20261110 coverage gaps

## 2. Hypothesis
p-adic Hodge theory relates the étale cohomology of a variety over a p-adic field to its de Rham cohomology. Perfectoid spaces provide a framework for comparing characteristic-0 and characteristic-p geometry.

Hypothesis: The p-adic Hodge structure of an elliptic curve might provide a new way to compare the curve over different fields, potentially revealing hidden structure in the discrete logarithm problem. Specifically, the Hodge-Tate decomposition might encode information about the group structure.

## 3. Preregistered prediction and falsification criterion
- **Statistic**: For a toy curve over Q_p, compute the Hodge-Tate weights and measure whether they correlate with ECDLP difficulty.
- **Prediction**: If p-adic Hodge theory carries ECDLP information, then curves with similar Hodge-Tate weights should have similar ECDLP difficulty.
- **Falsified if**: No correlation between Hodge-Tate weights and ECDLP difficulty across a sample of curves.
- **Positive control**: A curve with known special reduction (e.g., supersingular) should have different Hodge-Tate weights than a generic curve.

## 4. Method
1. Compute Hodge-Tate weights for a sample of elliptic curves over Q_p.
2. Measure correlation between Hodge-Tate weights and ECDLP difficulty.
3. Compare against null hypothesis (random pairing).

Cost: a few hours of implementation + computation, < 1 GB RAM, single core.

## 5. Classification
runnable_local. p-adic Hodge theory computation is feasible for small curves.

## 6. Closure conditions
- **Close positive**: If a correlation exists and can be exploited for a faster algorithm.
- **Close negative**: If no correlation exists across a representative sample.
- **Close obstructed**: If p-adic Hodge computation is infeasible at cryptographic sizes.

## 7. Novelty assessment
Not in the current 189-lead set. p-adic Hodge theory has not been applied to ECDLP in the repository's coverage.
