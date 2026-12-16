# Resume: Protocol 019 kernel-incidence execution

## Goal

Execute the frozen Protocol 019 kernel-incidence candidate and its matched
random control exactly once on EKS Spot, retain all complete, censored and
failed outcomes, and independently audit every retained scientific object.

## Lead / hypothesis

A fixed right-kernel graph chart converts the Protocol 018 affine
multiplication pencil into forty bilinear equations. The bounded question is
whether this exact encoding recovers the three inherited public witnesses and
whether its deterministic msolve work differs from the already frozen
support-matched random pencil.

## Spec

The protocol, frozen inputs, seed manifest, producer, verifier, schemas, Lean
proofs and source refreezes are under
`research/primefield_ic_kernel_incidence_20261210/`. The bundle builder binds
the complete tracked source closure. msolve is v0.11.0 commit
`cc044551f8e202d00691990fd3fd0b1226a88ea2`, one thread.

## State

The workflow builds and tests the exact selected revision without AWS
credentials. Its main-only experiment job checkpoints the published closure,
checks live budget and ordinary Spot-pool headroom, publishes a digest-pinned
image, submits one zero-retry command Job and preserves all available payload.
The result must later be imported into a separate add-only result PR.

## Next steps

1. Verify the workflow's selected source revision and build artifact hashes.
2. Require a successful S3 checkpoint plus live budget/pool receipts.
3. Publish one digest-pinned image and submit the fixed command request.
4. Poll only the retained Job identity; never resubmit after scientific input.
5. Download the exact Pod prefix and run the off-worker verifier.
6. Retain build, request, launcher, raw payload and verification artifacts.

## Runs in flight

The workflow appends its GitHub run ID, attempt, selected source revision,
image digest, request SHA, Job UID and Pod UID before checkpointing each state.
Outside a dispatched workflow there is no run in flight.

## Stop and success conditions

USD 3 total Protocol 019 cloud ceiling. At most 4 vCPU and 8 GiB for the pod;
one scientific thread, 900 seconds and 4 GiB process-tree RSS per candidate or
random invocation. The original deadline is two hours after the first
scientific input read. Scientific retries are zero. One infrastructure-only
retry is permitted only if retained evidence shows `[pcc:unverified]` no scientific input was
read. Exact completion and incomplete outcomes are those frozen in
`PROTOCOL.md`; no fitted replacement is permitted.

## Open questions

Whether either real arm completes, and whether completed deterministic solver
work differs outside exact A/A replay.
