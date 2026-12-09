# LEAD-NEW-diophantine-approx-general

## 1. Lead as recorded
- **id**: LEAD-NEW-diophantine-approx-general
- **family**: exotic (new)
- **disposition**: open_unexamined
- **title**: Diophantine approximation beyond Coppersmith — general approximation methods as a source of new structures for ECDLP
- **source**: devised 2026-12-08 by deep assessment of lead_sweep_20261110 coverage gaps

## 2. Hypothesis
Diophantine approximation studies how well real numbers can be approximated by rationals. Coppersmith's method uses lattice reduction to find small roots of polynomial equations.

Hypothesis: More general Diophantine approximation methods (e.g., simultaneous approximation, inhomogeneous approximation, approximation by algebraic numbers) might provide new ways to find relations among points on an elliptic curve.

## 3. Preregistered prediction and falsification criterion
- **Statistic**: For a toy curve with known point relations, measure whether general Diophantine approximation methods can find relations that Coppersmith's method misses.
- **Prediction**: If general Diophantine approximation provides new information, then it should find relations that Coppersmith's method does not find.
- **Falsified if**: General Diophantine approximation finds the same relations as Coppersmith's method for a sample of curves.
- **Positive control**: A known relation should be found by both methods.

## 4. Method
1. Implement general Diophantine approximation methods (simultaneous, inhomogeneous, algebraic).
2. Apply to a sample of elliptic curves to find point relations.
3. Compare against Coppersmith's method.
4. Measure whether new relations are found.

Cost: a few hours of implementation + computation, < 1 GB RAM, single core.

## 5. Classification
runnable_local. Diophantine approximation computation is feasible for small curves.

## 6. Closure conditions
- **Close positive**: If new relations are found that Coppersmith's method misses.
- **Close negative**: If no new relations are found across a representative sample.
- **Close obstructed**: If Diophantine approximation is infeasible at cryptographic sizes.

## 7. Novelty assessment
Not in the current 189-lead set. General Diophantine approximation (beyond Coppersmith) has not been applied to ECDLP in the repository's coverage.
