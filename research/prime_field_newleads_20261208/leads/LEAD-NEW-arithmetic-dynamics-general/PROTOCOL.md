# LEAD-NEW-arithmetic-dynamics-general

## 1. Lead as recorded
- **id**: LEAD-NEW-arithmetic-dynamics-general
- **family**: exotic (new)
- **disposition**: open_unexamined
- **title**: Arithmetic dynamics beyond Lattes — general dynamical systems on elliptic curves as a source of new structures for ECDLP
- **source**: devised 2026-12-08 by deep assessment of lead_sweep_20261110 coverage gaps

## 2. Hypothesis
Arithmetic dynamics studies the iteration of morphisms on algebraic varieties. For an elliptic curve E, the multiplication-by-m map [m]: E → E is a dynamical system. The Lattes approach uses the dynamics of the multiplication map.

Hypothesis: More general dynamical systems on E (e.g., compositions of isogenies, translations, or other morphisms) might have dynamical invariants (periodic points, entropy, Lyapunov exponents) that correlate with the discrete logarithm structure.

## 3. Preregistered prediction and falsification criterion
- **Statistic**: For a toy curve with a general dynamical system, measure whether the dynamical invariants correlate with ECDLP difficulty.
- **Prediction**: If arithmetic dynamics carries ECDLP information, then curves with similar dynamical invariants should have similar ECDLP difficulty.
- **Falsified if**: No correlation between dynamical invariants and ECDLP difficulty across a sample of curves.
- **Positive control**: A curve with known special dynamics (e.g., CM) should have different dynamical invariants than a generic curve.

## 4. Method
1. Implement general dynamical systems on elliptic curves (compositions of isogenies, translations).
2. Compute dynamical invariants (periodic points, entropy estimates).
3. Measure correlation between dynamical invariants and ECDLP difficulty.
4. Compare against null hypothesis (random pairing).

Cost: a few hours of implementation + computation, < 1 GB RAM, single core.

## 5. Classification
runnable_local. Arithmetic dynamics computation is feasible for small curves.

## 6. Closure conditions
- **Close positive**: If a correlation exists and can be exploited for a faster algorithm.
- **Close negative**: If no correlation exists across a representative sample.
- **Close obstructed**: If dynamical computation is infeasible at cryptographic sizes.

## 7. Novelty assessment
Not in the current 189-lead set. General arithmetic dynamics (beyond Lattes) has not been applied to ECDLP in the repository's coverage.
