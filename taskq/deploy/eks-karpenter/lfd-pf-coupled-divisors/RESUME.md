# Resume: LFD prime-field coupled divisors

## Goal

Execute the prospectively frozen nine-curve pilot once with all matched arms,
preserve every failed attempt, and replay the analysis only after an independent
receipt binds the raw bytes to an L2 Job and Pod. A timeout, zero-rank cell, or
failed 20% gate is retained data rather than a reason to resubmit.

## Two-commit freeze

The metadata checkout supplies the frozen protocol and this launch package.
The executable is compiled separately from the exact 40-hex commit in
`protocol.json#/freeze/commit`, with `LFD_SOURCE_COMMIT` set at compile time.
The protocol's analysis-script hash and every arm's instrument commit must bind
that checkout. Every arm also records the exact Rust 1.99.1 locked,
no-default-feature, `x86_64-unknown-linux-musl` build command. The image is not
a Git checkout; `build-info.json` records both the metadata and instrument
revisions and hashes both source closures.

## Fixed execution boundary

Submit exactly one `isolab.eks.command-request/v1` Job with zero retries,
`cpu=4`, `memory=16Gi`, `seconds=1800`, isolation profile `l2`, and instance
type `m8a.2xlarge`. This is the prospectively recorded pre-data deployment
amendment: the shared launcher enforces four CPUs for L2, and 16 GiB does not
fit the allocatable memory of `c8a.2xlarge`; `m8a.2xlarge` supplies 32 GiB.
The scientific process remains pinned to the first CPU allowed to the
container because the frozen protocol calls for one worker. Poll only with
read-only command-status requests; never submit a replacement Job.

## Admission and custody

Stop before publication or launch unless the OIDC checkpoint gate succeeds,
all three live budget receipts retain the declared headroom, and the
`cpu-l2-spot` pool admits the exact request. Retain metadata and instrument
publication checks, checkpoint, budget, pool, image, canonical request, initial
launcher receipt, every status receipt, server-side manifest, payload
`SHA256SUMS`, and the final L2 admission receipt.

The admission receipt must bind the raw SHA-256, binary SHA-256, protocol hash,
digest-pinned image, canonical request and manifest hashes, Job and Pod UIDs,
successful Pod exit, zero retries, `cpu-l2-spot`, `cpu-isolation=v6`, the L2
toleration, and requests equal to limits. Off-worker `analyse` and `verify-raw`
consume that receipt. The verifier reconstructs the frozen streams, systems,
signed relations, retry decisions, duplicates, and rank updates.

## Stop conditions

Do not launch on an identity, publication, checkpoint, budget, pool, bundle,
image, request, or manifest mismatch. Preserve partial output on worker or
analysis failure. Do not retry an ambiguous launch. The external msolve control
is not fabricated by this command Job; without its separate verified receipt,
the experiment cannot make the protocol's fastest-solver claim.
