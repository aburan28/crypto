# LEAD-NEW-hypergraph-decomp

## 1. Lead as recorded
- **id**: LEAD-NEW-hypergraph-decomp
- **family**: exotic (new)
- **disposition**: open_unexamined
- **title**: Hypergraph decomposition methods as a generalization of pair-table approaches for ECDLP
- **source**: devised 2026-12-08 by deep assessment of lead_sweep_20261110 coverage gaps

## 2. Hypothesis
Pair-table methods for ECDLP use a graph where vertices are factor-base points and edges are relations. A hypergraph generalization would use hyperedges (relations among k points for k > 2) instead of edges.

Hypothesis: Hypergraph methods might capture higher-order relations that pair-table methods miss. Specifically, a hypergraph decomposition of the relation structure might have different connectivity properties that could be exploited for a faster algorithm.

## 3. Preregistered prediction and falsification criterion
- **Statistic**: For a toy curve with known relation structure, measure whether the hypergraph decomposition has different connectivity properties than the pair-table graph.
- **Prediction**: If hypergraph methods provide new information, then the hypergraph should have different connectivity (e.g., different component sizes, different expansion properties) than the pair-table graph.
- **Falsified if**: The hypergraph decomposition has the same connectivity properties as the pair-table graph for a sample of curves.
- **Positive control**: A known relation structure (e.g., a complete graph) should have different hypergraph properties than a random structure.

## 4. Method
1. Implement hypergraph construction for ECDLP relations (using the relation structure from a toy index-calculus run).
2. Compute hypergraph invariants (component sizes, expansion, etc.).
3. Compare against pair-table graph invariants.
4. Test whether the hypergraph invariants provide new information.

Cost: a few hours of implementation + computation, < 1 GB RAM, single core.

## 5. Classification
runnable_local. Hypergraph computation is combinatorial; the comparison is statistical.

## 6. What a run cannot establish
The method is speculative; hypergraph methods may not provide new information beyond pair-table methods. The connection to a faster algorithm is tenuous.

## 7. Novelty assessment
Not in the current 189-lead set. Hypergraph methods have not been applied to ECDLP in the repository's coverage. The approach is genuinely novel but high-risk.
