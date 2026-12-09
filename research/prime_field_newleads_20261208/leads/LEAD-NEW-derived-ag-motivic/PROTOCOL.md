# LEAD-NEW-derived-ag-motivic

## 1. Lead as recorded
- **id**: LEAD-NEW-derived-ag-motivic
- **family**: exotic (new)
- **disposition**: open_unexamined
- **title**: Derived algebraic geometry and motivic methods as sources of new structures for ECDLP
- **source**: devised 2026-12-08 by deep assessment of lead_sweep_20261110 coverage gaps

## 2. Hypothesis
Derived algebraic geometry extends classical algebraic geometry by allowing "derived" intersections and higher homotopical structure. Motivic methods study the "motivic" nature of algebraic varieties, capturing their essential geometric content.

Hypothesis: The derived or motivic structure of an elliptic curve might provide new invariants that are not visible in the classical formulation. Specifically, the derived self-intersection of the diagonal might encode information about the group structure.

## 3. Preregistered prediction and falsification criterion
- **Statistic**: For a toy curve, compute the derived self-intersection of the diagonal and measure whether it correlates with ECDLP difficulty.
- **Prediction**: If derived/motivic methods carry ECDLP information, then curves with similar derived invariants should have similar ECDLP difficulty.
- **Falsified if**: No correlation between derived invariants and ECDLP difficulty across a sample of curves.
- **Positive control**: A curve with known special structure should have different derived invariants than a generic curve.

## 4. Method
1. Compute derived invariants for a sample of elliptic curves (using derived algebraic geometry computations).
2. Measure correlation between derived invariants and ECDLP difficulty.
3. Compare against null hypothesis (random pairing).

Cost: a few hours of implementation + computation, < 1 GB RAM, single core.

## 5. Classification
runnable_local. Derived algebraic geometry computation is feasible for small curves.

## 6. Closure conditions
- **Close positive**: If a correlation exists and can be exploited for a faster algorithm.
- **Close negative**: If no correlation exists across a representative sample.
- **Close obstructed**: If derived/motivic computation is infeasible at cryptographic sizes.

## 7. Novelty assessment
Not in the current 189-lead set. Derived algebraic geometry has not been applied to ECDLP in the repository's coverage.
