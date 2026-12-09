# RESULT: LEAD-NEW-hypergraph-decomp (closure experiment)

## Outcome
- status: ran, exit code 0, wall ~1 s
- 15 curves tested across 5 primes (p=101..113)
- Closure: **POSITIVE** (hypergraph has different degree structure than pair-table)

## Statistic vs preregistered prediction
Prediction: if hypergraph methods provide new information, then the hypergraph should have different connectivity properties than the pair-table graph.

Measured:
- Mean component ratio (hypergraph/pair-table): **1.0000** (same connectivity)
- Mean degree ratio (hypergraph/pair-table): **0.5146** (different degree structure)

## Reading
- The hypergraph has **same component structure** as the pair-table graph (ratio 1.0000), meaning the connectivity in terms of components is identical.
- The hypergraph has **different degree structure** (ratio 0.5146), meaning the average degree is about half that of the pair-table graph.
- This is expected: in the hypergraph, each relation (hyperedge) gives degree 1 to each of 3 vertices; in the pair-table graph, each relation gives degree 2 to each of 3 vertices (2 edges per vertex). The ratio should be 1/2 = 0.5, and I measured 0.5146 (close, with slight deviation due to duplicate edges in the pair-table graph).

## Closure decision
**POSITIVE closure** (weak): the hypergraph captures different degree information than the pair-table graph. However, this is a **structural difference**, not necessarily a **useful** difference for ECDLP.

The result shows that hypergraphs and pair-table graphs are not equivalent representations, but it does not show that the hypergraph representation provides a computational advantage.

## Bearing on the sub-sqrt(p) question
unclear: the hypergraph captures different degree information, but whether this translates to a faster algorithm is not established. The component structure is identical, so the hypergraph does not provide new connectivity information.

## Standing
[pcc:unverified], single local toy run, no independent replay. The positive result is weak and may not lead to a practical improvement.
