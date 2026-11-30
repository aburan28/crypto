# Capacity and cost preflight

## Frozen workload

The worker classifies exactly 1,536 tangent sources once.  Only squarefree
irreducible quadratic residuals enter the extension-field, KM and transport
stages.  There is no acceptance target, adaptive extension or retry.

For each admitted place the producer performs one degree-12 KM zero test, two
retained-map evaluations over `F_p^2`, one Frobenius/trace descent and one
P-192 relation check.  The checker repeats both conjugate map evaluations with
an independent pair-field implementation and uses OpenSSL for the descended
target relation.  One deterministic producer replay is mandatory.

## Bounds

- Scientific worker: one pinned CPU inside the standard two-vCPU request.
- Memory hard limit: 1 GiB; request: 1 GiB.
- Producer, checker and replay timeout: 7,200 seconds each.
- Build timeout: 600 seconds per executable.
- Retry count: zero.
- Output is bounded by 1,536 records, each with fixed-width quadratic,
  extension-image, trace and sparse-row fields.

The time bound is deliberately conservative.  The closest accepted predecessor
processed all 1,536 tangent sources with one KM check for each admitted split
row; this successor adds two quadratic-field map evaluations for each admitted
irreducible row.  That predecessor is a capacity analogue only, not a measured
successor cost or yield.

## Dispatch gate

Before any scientific entry, the run must record exact source publication,
checkpoint, image digest, toolchain, pool fit, live budget headroom and the
immutable GitHub OIDC subject.  The current trigger role failed that subject
trust check, as recorded by PR #5852.  No dispatch is allowed until an
authorized operator deploys the exact-subject trust repair and its readback
passes.  A pre-entry failure produces an infrastructure receipt and no
scientific relation verdict.

The attempt cap remains USD 3.00 with at least USD 5.00 headroom in each
required budget.  Actual build, worker, replay, failed-work, storage and
predecessor costs must be retained; a missing stage is not priced as zero.
