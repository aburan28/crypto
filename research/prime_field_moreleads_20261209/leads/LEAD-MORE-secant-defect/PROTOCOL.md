# LEAD-MORE-secant-defect

## Lead record

- **Family**: tensor algebraic geometry / solver structure.
- **Disposition**: `proposed_unrun`; very high risk; `[pcc:unverified]`.
- **Title**: Secant defect in symmetric Semaev tensors as a route to low-rank solving.
- **Repository distinction**: tensor networks and hashed tensor encodings are
  present; this lead tests Terracini tangent rank and explicit defect-driven
  decomposition rather than tensor storage alone.

## Mechanism and hypothesis

Write the declared Semaev/factor-base system as a symmetric coefficient tensor.
Secant varieties model sums of rank-one tensors, and Terracini's lemma computes
their tangent spaces at general points.  A persistent defect could expose
low-rank structure invisible to degree-only Macaulay analysis.

The lead has a mandatory algorithmic bridge: a measured defect must yield an
explicit low-rank decomposition that reduces exact relation-solving cost.
Defect without that bridge closes the proposed attack route negatively.

## Frozen experiment

1. Freeze the tensor construction, variable partitions, symmetrization and
   coefficient field.  Begin at small `m` where the full tensor fits memory.
2. Sample general points under the frozen seed manifest and compute tangent
   spans and exact ranks over `F_p`.  Compare expected dimension, measured
   dimension and defect with a support-matched random tensor null.
3. Repeat across curves and growing sizes.  Check characteristic-specific
   degeneracies and do not transfer characteristic-zero statements without
   verification.
4. On any defective case, construct an explicit low-rank decomposition and use
   it in the same exact relation solver.  Recover and verify every root.
5. Positive control: a known defective small Segre/Veronese example.  A/A:
   two independent null tensors.

## Decision conditions

- **Positive**: defect exceeds the A/A null spread persistently and the explicit
  defect-driven solver achieves fully charged candidate/baseline cost at most
  0.90 with identical checked roots.
- **Negative for this protocol**: no defect beyond the null, or a measured
  defect yields no cheaper exact decomposition.
- **Obstructed**: tensor materialization, tangent computation or low-rank
  recovery exceeds the solver budget before a comparison.
- **Inconclusive**: the known defective control is not detected.

## What this cannot establish

Generic secant classifications do not determine specialized finite-field
Semaev tensors.  A dimension anomaly is not an ECDLP algorithm until the
explicit decomposition and full-cost gates pass.
