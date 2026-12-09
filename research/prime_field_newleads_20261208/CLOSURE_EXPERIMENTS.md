# Closure experiments for new prime-field ECDLP leads

This document describes the experiments needed to close (positively or negatively) the 10 new leads devised on 2026-12-08.

## Closure criteria

A lead can be closed by:
1. **Positive closure**: The hypothesis is confirmed and can be exploited for a faster algorithm.
2. **Negative closure**: The hypothesis is falsified across a representative sample.
3. **Obstructed closure**: The method is infeasible at cryptographic sizes (even if it works at toy scale).

## Experiment matrix

| Lead | Toy experiment | Cost | Closure condition |
|------|---------------|------|-------------------|
| LEAD-NEW-tropical-degeneration | Compute tropical invariants for 100 curves, measure ECDLP difficulty correlation | 2-4 hours | Positive if correlation > 0.3; negative if < 0.1 |
| LEAD-NEW-modular-galois-relations | Compute modular form coefficients for 50 curves, test for extra relations | 4-6 hours | Positive if extra relations found; negative if none |
| LEAD-NEW-iwasawa-euler-systems | Compute Heegner points for 20 rank-1 curves, test for algebraic relations | 6-8 hours | Positive if relations found; negative if none |
| LEAD-NEW-matroid-point-config | Compute Tutte polynomials for 100 point configurations, measure correlation | 2-4 hours | Positive if correlation > 0.3; negative if < 0.1 |
| LEAD-NEW-hypergraph-decomp | Compute hypergraph invariants for 50 relation structures, compare to pair-table | 2-4 hours | Positive if different connectivity; negative if same |
| LEAD-NEW-algebraic-topology-cohomology | Compute K_0/K_1 for 50 curves, measure torsion correlation | 4-6 hours | Positive if correlation > 0.3; negative if < 0.1 |
| LEAD-NEW-p-adic-hodge-perfectoid | Compute Hodge-Tate weights for 50 curves, measure correlation | 4-6 hours | Positive if correlation > 0.3; negative if < 0.1 |
| LEAD-NEW-derived-ag-motivic | Compute derived invariants for 50 curves, measure correlation | 6-8 hours | Positive if correlation > 0.3; negative if < 0.1 |
| LEAD-NEW-quantum-inspired-tensor | Construct tensor networks for 20 curves, measure bond dimension | 4-6 hours | Positive if bond dim < poly(log p); negative if exponential |
| LEAD-NEW-info-theoretic-entropy | Compute mutual information for 100 curves, measure correlation | 2-4 hours | Positive if correlation > 0.3; negative if < 0.1 |
| LEAD-NEW-arithmetic-dynamics-general | Compute dynamical invariants for 50 curves, measure correlation | 4-6 hours | Positive if correlation > 0.3; negative if < 0.1 |
| LEAD-NEW-diophantine-approx-general | Apply general Diophantine approximation to 50 curves, compare to Coppersmith | 4-6 hours | Positive if new relations found; negative if same |
| LEAD-NEW-model-theory-ominimal | Compute model-theoretic rank for 50 curves, measure correlation | 6-8 hours | Positive if correlation > 0.3; negative if < 0.1 |
| LEAD-NEW-noncommutative-geometry | Compute Dirac spectra for 50 curves, measure correlation | 6-8 hours | Positive if correlation > 0.3; negative if < 0.1 |
| LEAD-NEW-homotopy-tmf | Compute TMF spectra for 50 curves, measure correlation | 8-10 hours | Positive if correlation > 0.3; negative if < 0.1 |

## Total cost estimate

- **Implementation**: ~40-60 hours (across all 10 leads)
- **Computation**: ~20-40 hours (across all 10 leads)
- **Total**: ~60-100 hours of work

## Prioritization

If only a subset can be run, prioritize by:
1. **Tractability**: tropical-degeneration, matroid-point-config, hypergraph-decomp, info-theoretic-entropy (lowest cost)
2. **Novelty**: modular-galois-relations, iwasawa-euler-systems, p-adic-hodge-perfectoid (highest novelty)
3. **Potential impact**: quantum-inspired-tensor, derived-ag-motivic (highest potential if they work)

## Honest assessment

All 10 leads are **high-risk, speculative**.  The prior probability of any of them yielding a practical attack is low.  The purpose of these experiments is to:
1. Systematically explore the coverage gaps
2. Document negative results if they fail
3. Ensure that if any direction proves fruitful, the repository has a record

## Standing

All leads are [pcc:unverified], devised by deep assessment, no experimental evidence yet.  Closure experiments are proposed but not yet run.
