# BTMS1 whole-function carry-alias audit

Frozen: 2026-12-08T08:57:39Z, before any width-three alias audit

Status: deterministic successor test; no SAT or proof-checker call

## Question

The normalized width-two models 5 and 7 remove one carry gate because the
cross-term carry is already the top output bit. Does exact alias elimination
find an analogous recurring gate in the canonical schoolbook multiplier at
width three, or is the seven-gate result a width-two boundary identity?

This audit tests only equality of complete Boolean signal functions. It does
not search arbitrary rewrites, change gate truth tables, invoke SAT, or inspect
the held-out widths before the training decision. `[pcc:unverified]`

## Frozen transform

For a registered control at width `w`:

1. apply the already committed local semantic normalizer;
2. exhaustively evaluate every constant, input and gate signal on all
   `2^(2w)` primary assignments;
3. scan gates in topological order and replace a nonconstant gate only when
   its complete truth bit-vector equals an already available constant, input
   or retained gate bit-vector;
4. choose the earliest available equal signal, remove output-dead gates, pad
   the fixed slot shape with `CONST0`, and recompute the shared order; and
5. exhaustively compare source and transformed outputs and replay exact
   multiplication before strict lowering.

There is no hash shortcut: equality means every truth-vector word is equal.
No complement, pair-function, implication, reassociation, common-subexpression
or approximate match is admitted.

The protocol, implementation, tests and exact runner hash must be committed
and remotely published before the width-three command.

## Controls

- Width two is the planted positive control: exactly one nonconstant alias
  must recover a seven-live-gate multiplier and exhaustive multiplication must
  pass.
- Known constant and primary-input truth signatures must match fixed bit
  patterns.
- Repeated alias normalization must be byte deterministic.
- An output mutation must create an exhaustive semantic difference.
- Every retained candidate records source/transformed hashes, complete alias
  entries, strict reports, exact operation counts and empty stderr.
- A separate pre-alias runner must replay every admitted transformed output.

## Sequential cells and holdout

1. Reproduce width two from the exact committed runner.
2. Run width three as the sole training/generalization cell.
3. Open held-out widths four and five only if width three has at least one
   nonconstant alias, exhaustive controls pass, and the transformed circuit is
   no worse than its normalized baseline in strict width and exact operations.

A timeout or resource stop is censored. It never counts as absence of an
alias.

## Measurements and decisions

Record aliases, live gates, strict vertices/edges/degree, certified lower and
upper width, exact table operations, canonical digest and explicit orders.

- **RECURS:** width three has an exact nonconstant alias and no strict-width or
  operation regression. Open the frozen held-out cells, then require the same
  typed carry position to recur before proposing a family lemma.
- **WIDTH_TWO_ONLY_STOP:** width two reproduces but width three completes with
  zero nonconstant aliases. Close the seven-gate carry-elision lead without
  opening widths four or five.
- **REGRESSION_STOP:** an alias exists at width three but the strict score is
  worse. Preserve the identity but close it as a tensor-cost lead.
- Any semantic, determinism, mutation or replay failure is **INVALID**.

If and only if the lead recurs through held-out cells, the next protocol must
add separator flattening ranks, exact precision growth, peak contraction
memory and a family proof before relation-network composition. No result here
is a multiplier-family or index-calculus claim. `[pcc:unverified]`
