# LEAD-NEW-iwasawa-euler-systems

## 1. Lead as recorded
- **id**: LEAD-NEW-iwasawa-euler-systems
- **family**: exotic (new)
- **disposition**: open_unexamined
- **title**: Iwasawa theory and Euler systems as a source of p-adic relations for ECDLP
- **source**: devised 2026-12-08 by deep assessment of lead_sweep_20261110 coverage gaps

## 2. Hypothesis
Iwasawa theory studies the growth of class groups in towers of number fields. Euler systems (e.g., Kolyvagin's system of Heegner points) provide relations between these class groups and L-functions.

Hypothesis: For an elliptic curve E/Q, the Euler system of Heegner points (or more generally, Kato's Euler system) might provide a family of algebraic relations that could be used to construct a new type of index calculus. Specifically, the p-adic L-function might encode information about the discrete logarithm structure that is not visible in the algebraic formulation.

## 3. Preregistered prediction and falsification criterion
- **Statistic**: For a toy curve with known Heegner points, measure whether the Euler system relations can be used to construct a non-trivial index-calculus relation.
- **Prediction**: If Euler systems provide useful relations, then the Heegner points should satisfy algebraic relations that can be detected by linear algebra.
- **Falsified if**: No such relations exist beyond the known ones for a sample of curves.
- **Positive control**: A curve with rank 1 should have a non-trivial Heegner point (by Gross-Zagier), providing a positive control.

## 4. Method
1. Compute Heegner points for a sample of curves (using Sage/PARI or a custom implementation).
2. Test for algebraic relations among the Heegner points using linear algebra.
3. For rank-1 curves, verify that the Heegner point is non-trivial (positive control).
4. Test whether the relations can be used to construct an index-calculus relation.

Cost: a few hours of implementation + computation, < 1 GB RAM, single core.

## 5. Classification
runnable_local. Sage/PARI can compute Heegner points; the relation test is linear algebra.

## 6. What a run cannot establish
The method is highly speculative; Heegner points are related to the rank (Birch-Swinnerton-Dyer), not directly to ECDLP. The connection to index calculus is tenuous and may not exist.

## 7. Novelty assessment
Not in the current 189-lead set. Iwasawa theory has not been applied to ECDLP in the repository's coverage. The approach is genuinely novel but very high-risk.
