# LEAD-NEW-algebraic-topology-cohomology

## 1. Lead as recorded
- **id**: LEAD-NEW-algebraic-topology-cohomology
- **family**: exotic (new)
- **disposition**: open_unexamined
- **title**: Étale/crystalline cohomology and K-theory as sources of new algebraic invariants for ECDLP
- **source**: devised 2026-12-08 by deep assessment of lead_sweep_20261110 coverage gaps

## 2. Hypothesis
Étale cohomology and crystalline cohomology provide powerful invariants for algebraic varieties. For an elliptic curve E over a finite field F_p, the étale cohomology H^1(E, Z_l) is a 2-dimensional Z_l-module with Frobenius action. The characteristic polynomial of Frobenius determines #E(F_p).

Hypothesis: Higher cohomology groups (H^2, K-theory) might encode additional structure about the discrete logarithm problem that is not visible in H^1. Specifically, the K_0 or K_1 groups of the curve might have torsion that correlates with the ECDLP difficulty.

## 3. Preregistered prediction and falsification criterion
- **Statistic**: For a toy curve, compute the K_0 or K_1 group and measure whether its torsion correlates with ECDLP difficulty.
- **Prediction**: If K-theory carries ECDLP information, then curves with similar K-theory torsion should have similar ECDLP difficulty.
- **Falsified if**: No correlation between K-theory torsion and ECDLP difficulty across a sample of curves.
- **Positive control**: A curve with known special structure (e.g., CM) should have different K-theory than a generic curve.

## 4. Method
1. Compute K_0 and K_1 for a sample of elliptic curves (using algebraic K-theory computations).
2. Measure correlation between K-theory torsion and ECDLP difficulty.
3. Compare against null hypothesis (random pairing).

Cost: a few hours of implementation + computation, < 1 GB RAM, single core.

## 5. Classification
runnable_local. Algebraic K-theory computation is feasible for small curves.

## 6. Closure conditions
- **Close positive**: If a correlation exists and can be exploited for a faster algorithm.
- **Close negative**: If no correlation exists across a representative sample.
- **Close obstructed**: If K-theory computation is infeasible at cryptographic sizes.

## 7. Novelty assessment
Not in the current 189-lead set. Algebraic topology has not been applied to ECDLP in the repository's coverage.
