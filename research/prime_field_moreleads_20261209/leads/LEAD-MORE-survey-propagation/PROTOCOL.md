# LEAD-MORE-survey-propagation

## Lead record

- **Family**: SAT/CSP solver / statistical message passing.
- **Disposition**: `proposed_unrun`; high risk; `[pcc:unverified]`.
- **Title**: Survey-guided decimation for digit-presented Semaev constraints.
- **Repository distinction**: CDCL, XOR and PDP solving are present; this lead
  tests survey propagation as a separate heuristic front end with exact CDCL
  completion.

## Mechanism and hypothesis

Survey propagation estimates structure in clusters of satisfying assignments
and fixes highly biased variables.  Digit constraints create a sparse factor
graph on which such messages might expose useful variable orderings before
CDCL begins.

The method is incomplete and can become paramagnetic or fail to converge.
Every fixed variable is therefore only a heuristic assumption until the exact
solver and curve check accept the result.

## Frozen experiment

1. Use one frozen Boolean/digit encoding for present and absent decomposition
   instances.  Record clause-variable incidence, XOR handling and all field
   equations used to generate it.
2. Freeze message schedule, damping, iteration cap, decimation fraction and
   random streams before outcomes.  Run survey propagation, then the same CDCL
   binary on the residual formula.
3. Compare against CDCL alone and against random-bias decimation with the same
   number of fixed variables.  Include planted-satisfiable and planted-unsat
   controls.
4. Count message updates, iterations, decimations, conflicts, propagations,
   restarts and exact fallback work.  Verify every satisfying assignment and
   recovered relation independently.
5. Repeat on development and fresh holdout sizes; retain nonconvergence and
   timeouts as outcomes.

## Decision conditions

- **Positive**: fully charged candidate/baseline solver cost is at most 0.90
  on three consecutive sizes and holdouts, with zero unverified assignments.
- **Negative for this protocol**: messages are paramagnetic/nonconvergent or
  the gain is no greater than random decimation and A/A.
- **Obstructed**: message storage, updates or repeated decimation cost more
  than CDCL despite useful biases.
- **Inconclusive**: planted controls are misclassified or the encoding is not
  equivalent to the original polynomial system.

## What this cannot establish

A heuristic satisfying assignment is not a proof of unsatisfiability.  Absent
systems require the exact solver to finish before a negative query is used.
