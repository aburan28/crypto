# LEAD-MORE-spectral-relation-graph

## Lead record

- **Family**: generic decomposition / spectral graph algorithms.
- **Disposition**: `proposed_unrun`; high risk; `[pcc:unverified]`.
- **Title**: Spectral edge selection for relation rank per unit construction cost.
- **Repository distinction**: pair tables, hypergraphs and graph rank are
  present; this lead tests whether spectral information selects a cheaper
  high-rank subgraph rather than merely describing connectivity.

## Mechanism and hypothesis

Vertices are canonical factor-base points and edges are checked pair
relations.  Spectral sparsification or expander-guided edge order might retain
rank while constructing fewer edges than a uniform pair table.

The hypothesis has two independent gates: spectral statistics must predict
which edges add rank, and the resulting edge set must reduce fully charged
cost.  A large spectral gap alone is not a positive result.

## Frozen experiment

1. Enumerate the complete pair-relation graph on small bases and freeze its
   vertex/edge identities.  Compute exact connected components and relation
   rank.
2. Compute the declared spectral quantities with native arithmetic.  Apply
   frozen spectral-sparsification and expander-order rules to select edges.
3. Compare selected edges with uniform random and greedy rank-maximizing edges
   of the same cardinality.  Recompute every relation and exact matrix rank.
4. Charge complete-graph construction if the spectrum requires it, eigensolver
   work, selected-edge verification, linear algebra and any downstream descent.
   Also test a local spectrum approximation that avoids the full graph.
5. Positive control: a planted graph with a known sparse rank-preserving
   expander.  Null: a random regular graph with matched degree.

## Decision conditions

- **Positive**: selected edges preserve or increase rank and total
  candidate/baseline cost is at most 0.90 on the frozen panel and holdouts.
- **Negative for this protocol**: spectral statistics do not predict incremental
  rank, or selected edges perform no better than uniform/greedy controls.
- **Obstructed**: full-graph or eigensolver setup dominates any saving, and the
  local approximation also fails the cost gate.
- **Inconclusive**: the planted expander control is not preserved or exact rank
  cannot be computed.

## What this cannot establish

This remains generic decomposition.  Spectral mixing does not itself create
new relations, raise relation probability, or establish an algebraic attack.
