# LEAD-MORE-compiled-decomposition

## Lead record

- **Family**: decomposition oracle / knowledge compilation.
- **Disposition**: `proposed_unrun`; high risk; `[pcc:unverified]`.
- **Title**: Reusable d-DNNF/SDD objects for factor-base decomposition queries.
- **Repository distinction**: SAT encodings and retained setup are present;
  this lead tests a compiled, queryable representation rather than a solver
  trace reused only as a cache.

## Mechanism and hypothesis

For fixed curve, base and arity, compile the decomposition predicate into a
deterministic decomposable circuit.  Conditioning on a target then supports
consistency, counting and model enumeration in time polynomial in the compiled
artifact.  If many residuals share the artifact, compilation might amortize.

The central risk is that compilation is as hard as exhaustive solving and the
artifact is exponentially large.  Tractable queries are polynomial in artifact
size, not automatically cheap in the original problem.

## Frozen experiment

1. Encode a small fixed-base `m = 3` decomposition predicate as CNF with an
   exact native encoder.  Freeze variable meaning and target-conditioning map.
2. Compile to d-DNNF and, if supported, SDD.  Record nodes, edges, bytes,
   compilation work and every cache lookup.
3. Condition on a frozen sequence of coordinate-only targets.  Enumerate all
   models within a declared cap and compare each with fresh SAT and exact
   enumeration.  Verify every returned relation by curve arithmetic.
4. Measure cold one-target cost first.  Separately measure cumulative cost and
   break-even over 64, 256 and 1024 targets without calling the batch a
   one-target result.
5. Positive control: a small predicate with a known compact d-DNNF.  Negative
   control: a planted target with no model.

## Decision conditions

- **Positive**: compiled answers are exact, query cost is at most 10% of fresh
  SAT, break-even occurs within 64 targets, and cold one-target cost is
  reported separately.  A component cost reduction additionally requires the
  common 0.90 fully charged ratio on the declared workload.
- **Negative for this protocol**: no amortization occurs by 1024 targets or
  compiled and exact answers disagree.
- **Obstructed**: compilation nodes/bytes exceed the explicit `B^3`
  relation-enumeration reference or the frozen memory cap.
- **Inconclusive**: the compact positive control fails or model enumeration is
  truncated before comparison.

## What this cannot establish

Amortized multi-target throughput does not establish a cold one-target ECDLP
cost reduction.  A compact artifact on a toy base does not imply compactness as
the base grows.
