# LEAD-NEW-matroid-point-config

## 1. Lead as recorded
- **id**: LEAD-NEW-matroid-point-config
- **family**: exotic (new)
- **disposition**: open_unexamined
- **title**: Matroid theory of point configurations as a source of combinatorial invariants for ECDLP
- **source**: devised 2026-12-08 by deep assessment of lead_sweep_20261110 coverage gaps

## 2. Hypothesis
A set of points on an elliptic curve E(F_p) forms a point configuration. The matroid of this configuration (encoding linear dependencies among the points when embedded in projective space) might have invariants that correlate with the discrete logarithm structure.

Specifically: for a factor base V = {P_1, ..., P_B} ⊂ E(F_p), the matroid of V (or of a related configuration) might have a Tutte polynomial or other invariant that encodes information about the discrete logarithms of the points.

## 3. Preregistered prediction and falsification criterion
- **Statistic**: For a toy curve with known point configuration, measure whether the matroid's Tutte polynomial correlates with the difficulty of a toy ECDLP instance.
- **Prediction**: If matroid invariants carry ECDLP information, then configurations with similar Tutte polynomials should have similar ECDLP difficulty.
- **Falsified if**: No correlation between Tutte polynomials and ECDLP difficulty across a sample of configurations.
- **Positive control**: A configuration with a known algebraic structure (e.g., a subgroup) should have a different Tutte polynomial than a random configuration.

## 4. Method
1. Implement matroid computation for point configurations on elliptic curves (using the embedding in projective space).
2. Compute the Tutte polynomial for a sample of configurations.
3. Measure correlation between Tutte polynomials and ECDLP difficulty.
4. Compare against null hypothesis (random pairing of polynomials and difficulty).

Cost: a few hours of implementation + computation, < 1 GB RAM, single core.

## 5. Classification
runnable_local. Matroid computation is combinatorial; the correlation test is statistical.

## 6. What a run cannot establish
The method is speculative; matroid invariants may not capture the group structure. The connection to ECDLP is tenuous and may not exist.

## 7. Novelty assessment
Not in the current 189-lead set. Matroid theory has not been applied to ECDLP in the repository's coverage. The approach is genuinely novel but high-risk.
