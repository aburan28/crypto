# Pre-source amendment: model-blocking mutation

Frozen 2026-12-10 after the source-free protocol checkpoint and before any
candidate source, truth census or solver execution. This file has precedence
over item 8 in `PROTOCOL.md` and the matching final entry of
`protocol.json`. Every other protocol field is unchanged. `[pcc:unverified]`

## Defect in the proposed mutation

The original item 8 asked the mutation suite to block a coefficient assignment
instead of the decoded six-index support. On the admitted domain, the six
distinct base jet rows have rank six. Once a support satisfies the
prescribed-element span equation, its six coefficients are therefore unique.
Blocking that coefficient vector also blocks exactly that support. It is not a
semantic mutation and need not have a rejecting witness.

This was detected by reviewing the linear-algebra invariant before source
generation. No formula, truth set or solver output existed.

## Replacement

Replace mutation 8 with:

> After the second decoded model, emit a copy of the first support-blocking
> assertion instead of blocking the second support.

Use a deterministic tiny query with at least two valid supports. The next
solver call must repeat the unblocked second support; the runner must reject
that duplicate. If the exhaustive tiny census supplies no multi-output query,
the control is `INDETERMINATE` and candidate execution stops.

The replacement tests the intended invariant: enumeration blocks semantic
supports, and every decoded support can appear at most once before final
UNSAT. It does not depend on non-unique coefficient witnesses.
