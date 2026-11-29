# Rust local-run recovery

## Goal

Pursue the original minimum80-bit prime End-conductor crossing, explicit quotient
and non-kernel images, and matched measured endpoint ECDLP. Keep the40-bit
intermediate and prior26-bit crossing at their actual scopes.

## State

The 2026-11-19 workspace was replaced before its uncommitted 40-bit map output
was collected. Its outcome is unknown. This directory recovers the exact public
candidate values and three input points from the retained tool response, rather
than pretending the original raw files or successful map were recovered.
Candidate degree841409508619 is40bits; field modulus is82bits and the separately
chosen subgroup2147487623 is32bits. A candidate is not a completed crossing.
[pcc:unverified]

The original minimum80-bit prime End-conductor crossing, explicit quotient and
non-kernel images, and matched measured endpoint ECDLP remain the acceptance
criteria. Prior published [Rust26-bit map evidence](../rust-evaluator-20261119/README.md)
and [matched baseline](../twist-transport-20261119/README.md) survive in merged
PR #4723. No new runtime or conductor certificate is reported here.

Rust receipt tools serialize the recovered candidate and a future completed
evaluator output for independent PARI checks. They perform no curve verification
or constructor work. Actual construction remains the repository's Rust
`ecbench isogeny-evaluate`, with disclosed FLINT/GMP primitive dependencies.
The lost uncommitted general candidate generator has not been recovered.
Both restored Rust receipt programs pass `cargo check --locked`; rustfmt check
passes after a retained initial formatting diagnostic. These are static checks,
not executed receipt or mathematical verification. First-build source before
formatting is retained under build-a-source; pre-build-b.sha256 binds the final
formatted source and lockfile. [pcc:unverified]

## Lead / hypothesis

Reuse the existing maximal-CM family and complete Rust twist evaluator, rather
than infer an evaluated crossing from Frobenius-conductor parameters. Fresh
source checks may reject a transcription error. Actual quotient, point images
and independent conductor/dual checks determine whether a crossing was executed.

## Spec

Before any experiment, satisfy `scripts/checkpoint.sh gate`. Current restored
workspace has no S3 checkpoint upload token or AWS credentials. The check fails;
do not launch a study by treating it as a build or bypassing the gate. Conductor
v0.1.11 was restored via its SHA-checked release; a local control plane's scope
check passes. This local plane does not establish cross-machine ownership.

After checkpoint access is restored, build the Rust receipt helpers with this
directory's Cargo manifest and rebuild the existing ecbench CLI from its pinned
source. Reconstruct the FLINT bridge using the preserved [C wrapper and build
receipt](../rust-evaluator-20261119/build-a/ffi-command.json), adapting installed
library paths and recording new hashes. Old deleted binary hashes are not hashes
of a future build. Install PARI/GP if absent.

## Next steps

After access is restored, copy this study README to `.resume/RESUME.md`, push a
checkpoint and run `scripts/checkpoint.sh gate`. The repository currently tracks
an unrelated lane's root resume file: preserve it in Git and do not include a
replacement of that lane's resume in this PR. The study README is this task's
durable handoff.

The next experiment is fresh source revalidation: run `prepare-candidate-audit`
with a never-used output directory, then `check-candidate.gp` with
`CANDIDATE_AUDIT_INPUT` and `CANDIDATE_OUT` pointing inside it. Bound independent
PARI at120seconds/512MB stack and retain exit/stdout/stderr. Require all checks
to pass before running the recovered main.txt. PARI write appends: never reuse
an output directory after failure. [pcc:unverified]

For the next map, freeze source/binary/bridge/input/host hashes first. Use twist
scale2, max-window1000000, block1000000 and projective-batch64. Cap the whole
main call at900seconds and12GiB address space. Hold the existing internal lock;
do not take the same lock externally. No build, audit or other measurement may
overlap the timed call. Capture complete output, exit and whole-process resource
times. No output or timeout establishes a completed crossing. If it completes,
serialize with `prepare-map-audit` and independently run `check-main.gp` via
`MAP_AUDIT_INPUT`. Probe/dual evaluation, normalized composition and the full
32-target/six-round endpoint measurement panel still follow under a separately
frozen protocol. Current tests/checkers have not run on this replacement host.
[pcc:unverified]

## Runs in flight

No cryptographic experiment is running. The old40-bit job has an unknown outcome
and is absent from this replacement host. Local Conductor/PostgreSQL are setup
services, not curve experiments. S3 publication has not occurred.

## Stop and success conditions

Do not start a run unless checkpoint upload/gate passes. Preserve all fresh
source-check or main-call errors and capped runs. An intermediate crossing needs
an actual complete quotient and checked images; the full objective still needs
at least80-bit prime ratio and matched measured endpoint ECDLP. A source
certificate, successful type-check or a PR does not satisfy those criteria.

Sources checked: retained `CM_ARGUMENT.md`, `NEXT_LOCAL.md`, actual Rust evaluator
and original signed-input evidence. This reuses the same CM construction family;
no novelty, world-record, high-fidelity wall comparison or formal-proof claim.
Knowledge-base tools are unavailable in this runtime.
