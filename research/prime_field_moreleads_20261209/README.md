# A second batch of prime-field ECDLP leads

**Date**: 2026-12-09
**Status**: proposals only; no experiment in this batch has been run.

## Scope and prior-work boundary

This directory adds 15 leads to the 189-lead inventory in
`research/lead_sweep_20261110/` and the 15 leads in
`research/prime_field_newleads_20261208/`.  The exact mechanism of each new
lead was checked against those two inventories.  This is a
repository-scoped novelty statement, not a claim of world-first novelty.
The shared knowledge base could not be queried because `kb_status` failed
with `disk I/O error`; `SOURCES.md` records that gap and the literature used
instead.

The batch deliberately avoids the earlier pattern of correlating an exotic
curve invariant with toy ECDLP time.  Each lead below must produce a
relation, solve a decomposition system, refute one, or reduce a priced
component.  A correlation without such a mechanism is not a positive
result.

## Lead inventory

| ID | Mechanism under test | Primary baseline |
|---|---|---|
| `LEAD-MORE-additive-energy-oracle` | Popular factor-base sums as a decomposition oracle | Uniform enumeration/table on the same base |
| `LEAD-MORE-incidence-guided-base` | Collinearity-rich bases yielding cheap independent relations | Random base of the same size |
| `LEAD-MORE-toric-sparse-resultant` | Newton-polytope-aware elimination of Semaev systems | Dense Macaulay/F4 on identical generators |
| `LEAD-MORE-sparse-fglm` | Sparse multiplication matrices and Wiedemann order conversion | Dense FGLM or direct lex/F4 |
| `LEAD-MORE-border-basis` | Direct border-basis construction instead of DRL-to-lex conversion | Existing F4/FGLM pipeline |
| `LEAD-MORE-compiled-decomposition` | Reusable d-DNNF/SDD decomposition query object | Fresh SAT/enumeration per residual |
| `LEAD-MORE-survey-propagation` | Survey-guided decimation followed by exact CDCL | CDCL alone on the same CNF |
| `LEAD-MORE-cube-conquer` | Lookahead cubing of digit variables plus CDCL | Single-process CDCL without cubing |
| `LEAD-MORE-nullstellensatz-pruning` | Explicit low-degree certificates of absent decompositions | F4/exhaustive refutation |
| `LEAD-MORE-holonomic-telescoping` | Certified recurrences for target-parametrized relation counts | Re-enumeration at every target |
| `LEAD-MORE-spectral-relation-graph` | Spectral selection of relation edges for rank per unit cost | Uniform pair-table construction |
| `LEAD-MORE-secant-defect` | Tensor secant defect as a source of low-rank Semaev structure | Support-matched random tensor and ordinary F4 |
| `LEAD-MORE-randomized-relation-check` | Randomized algebraic filters with exact final verification | Exact verification of every candidate |
| `LEAD-MORE-blocking-set-base` | Finite-geometry coverage guarantees for three-point relations | Random base and complete line census |
| `LEAD-MORE-local-search-semaev` | GSAT/WalkSAT relation finding with exact fallback | CDCL alone, failed tries included |

All leads are `proposed_unrun`, high risk, and `[pcc:unverified]`.  No PCC
identifier is minted by this proposal batch.

## Common experimental contract

The detailed protocols are in `leads/<ID>/PROTOCOL.md`; the closure matrix is
in `CLOSURE_EXPERIMENTS.md`.

1. **Public/toy inputs only.**  Use synthetic short Weierstrass curves over
   the known Mersenne primes `p = 2^13-1`, `2^17-1`, `2^19-1`, and
   `2^31-1`.  For each seed, select nonsingular curves deterministically,
   record the group order and largest prime-order subgroup, and use a fixed
   generator.  Smaller `p = 13, 31, 127` fixtures are allowed for algebraic
   smoke tests, never for a scaling conclusion.
2. **Frozen randomness.**  Before outcomes, write a seed manifest containing
   every curve, base, target, solver, message-passing and holdout stream.
   Derive streams from
   `SHA256("prime-field-moreleads-20261209/<lead-id>/<stream>/v1")`.
   Tune only on development seeds and report fresh held-out seeds.
3. **Coordinate-only targets.**  A target enters through `(x(Q),y(Q))`.
   Known-scalar generation is fixture construction only and is excluded from
   the online interval.  Every proposed relation is independently checked by
   curve arithmetic; every completed DLP run checks `[k]G = Q`.
4. **Matched interval.**  Component experiments compare the same component
   on identical inputs.  End-to-end experiments charge curve/base setup,
   target generation, encoding, misses, restarts, all solver work, witness
   recovery, linear algebra, descent and final verification.  Cold one-target
   cost is primary; amortized cost is secondary and names its target count.
5. **Units.**  Report group additions, field operations by type, native table
   operations, memory and wall time.  Apply the repository's `w = 0, 0.1, 1`
   GAE band to unpriced native work.  Wall time requires the isolation and
   paired A/B rules; it is never the headline complexity metric.
6. **Controls.**  Include a support/cardinality-matched random null, an A/A
   copy of the baseline, and a planted positive control that must be detected.
   Preserve failed runs, timeouts and memory failures.  A failed control makes
   the affected result inconclusive, not negative.
7. **Native implementation.**  Any execution must use the repository's Rust
   tooling or another native backend.  No new Python research or benchmark
   driver is introduced here.
8. **Scaling.**  A component win is reported only at the measured component
   scope.  Exponent statements require at least four sizes.  No toy result is
   evidence of a cryptographic-scale attack.

## Uniform closure vocabulary

- **Positive closure**: the protocol's exact mechanism works and its fully
  charged candidate/baseline cost ratio is at most `0.90` on at least three
  consecutive development sizes and on held-out inputs, with every answer
  checked.  A lead-specific structural gate must also pass.
- **Negative closure for this protocol**: the structural gate fails, or the
  candidate shows no gain beyond the A/A spread across the frozen panel.
  This closes only the stated mechanism and parameter range; it is not a
  proof that the broader mathematical family cannot work.
- **Obstructed closure**: the mechanism works, but setup, memory, query,
  witness-recovery or verification cost exceeds the protocol's named budget.
  Record which cost is fatal.
- **Inconclusive**: controls fail, inputs are malformed, coverage is
  insufficient, or resource limits prevent the preregistered comparison.

A claim to reduce the cost of a complete ECDLP pipeline additionally requires the
repository's matched-rho, independent-replay, validation and dashboard rules.
None of those claims is made by this unrun batch.

## Tracking and execution boundary

Umbrella proposal PR:
https://github.com/isogeny-labs/crypto/pull/7581

`TRACKING.md` assigns every lead a protocol path and a future execution PR.
The execution PRs remain pending; merging the proposal does not mark any
experiment as performed.
