# LEAD-NEW-tropical-degeneration

## 1. Lead as recorded
- **id**: LEAD-NEW-tropical-degeneration
- **family**: exotic (new)
- **disposition**: open_unexamined
- **title**: Tropical/non-Archimedean degeneration of elliptic curves as a source of new invariants for ECDLP
- **source**: devised 2026-12-08 by deep assessment of lead_sweep_20261110 coverage gaps

## 2. Hypothesis
Tropicalization of an elliptic curve E over a non-Archimedean field (e.g., Q_p with its p-adic valuation) produces a tropical curve (a metric graph) whose combinatorial invariants (cycle length, edge lengths, genus) may encode information about the discrete logarithm structure that is not visible in the algebraic formulation.

Specifically: for E/Q_p with split multiplicative reduction, the tropicalization is a circle of length -v(j(E)). The group structure on E(Q_p) maps to a rotation on this circle. The discrete logarithm problem on E(Q_p) might reduce to a discrete logarithm on the tropical circle, which could have different complexity characteristics.

## 3. Preregistered prediction and falsification criterion
- **Statistic**: For a toy curve E/Q_p with known tropicalization, measure whether the tropical circle length correlates with the difficulty of a toy ECDLP instance.
- **Prediction**: If tropical invariants carry ECDLP information, then curves with similar tropical invariants should have similar ECDLP difficulty (measured by rho steps on a toy instance).
- **Falsified if**: No correlation between tropical invariants and ECDLP difficulty across a sample of curves with varying tropical invariants.
- **Positive control**: A known weak curve (e.g., anomalous curve) should show different tropical invariants than generic curves.

## 4. Method
1. Implement tropicalization for elliptic curves over Q_p (using the j-invariant and reduction type).
2. For a sample of curves with varying tropical invariants, compute toy ECDLP difficulty (rho steps on small subgroup).
3. Measure correlation between tropical invariants and ECDLP difficulty.
4. Compare against null hypothesis (random pairing of invariants and difficulty).

Cost: a few hours of implementation + computation, < 1 GB RAM, single core.

## 5. Classification
runnable_local. A stdlib/Python toy can compute tropical invariants and measure toy ECDLP difficulty.

## 6. What a run cannot establish
Toy sizes (p ≤ 2^20) are far below cryptographic sizes; tropical methods may not scale. The hypothesis is speculative and may not yield a practical attack even if the correlation exists.

## 7. Novelty assessment
Not in the current 189-lead set. Tropical geometry has not been applied to ECDLP in the repository's coverage. The approach is genuinely novel but high-risk.
