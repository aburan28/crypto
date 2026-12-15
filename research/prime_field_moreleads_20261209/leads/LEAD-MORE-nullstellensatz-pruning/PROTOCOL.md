# LEAD-MORE-nullstellensatz-pruning

## Lead record

- **Family**: algebraic proof complexity / absent-query refutation.
- **Disposition**: `proposed_unrun`; high risk; `[pcc:unverified]`.
- **Title**: Low-degree Nullstellensatz certificates for pruning impossible decompositions.
- **Repository distinction**: prior work measures solving degree; this lead asks
  whether absent queries have small explicit refutations that are cheaper than
  ordinary solving.

## Mechanism and hypothesis

If generators `f_1,...,f_s` have no common root in the declared algebraically
closed model, a Nullstellensatz certificate satisfies
`sum_i f_i g_i = 1`.  For a finite-field root domain, include the complete and
explicit field/domain equations needed for that semantics.  A small certificate
could refute an absent residual without a full F4 computation.

Finding a certificate may be harder than checking it.  Certificate search,
degree, sparsity and verification all belong in the cost ledger.

## Frozen experiment

1. Generate absent decomposition queries and establish absence by exhaustive
   enumeration at the smallest fixtures.  Include present queries as negative
   controls for the refutation procedure.
2. For each frozen degree bound `d`, solve for certificate coefficients using
   exact native linear algebra over `F_p`.  Record matrix dimensions, rank and
   every field operation.
3. Verify the polynomial identity independently, including all domain
   equations.  Compare certificate degree and total search cost with F4 and
   exhaustive refutation on the same query.
4. Test whether certificates transfer across targets only when their coefficients
   and domain assumptions are identical; do not assume target independence.
5. Positive control: an unsatisfiable system with a planted degree-one
   certificate.  Null: a support-matched system with no such certificate.

## Decision conditions

- **Positive**: checked certificates have degree below the incumbent
  refutation degree and fully charged candidate/baseline cost is at most 0.90
  on the required panel and holdouts.
- **Negative for this protocol**: the minimum degree found within the complete
  bounded search is no lower than ordinary refutation.  Label the degree bound;
  do not claim unbounded nonexistence.
- **Obstructed**: certificates exist but search, storage or verification costs
  exceed the incumbent.
- **Inconclusive**: the planted certificate is missed or exhaustive absence is
  not established on a smoke input.

## What this cannot establish

Proof-complexity lower bounds for unrelated formula families do not establish
hardness of Semaev systems.  Conversely, a toy certificate does not imply a
scalable pruning algorithm.
