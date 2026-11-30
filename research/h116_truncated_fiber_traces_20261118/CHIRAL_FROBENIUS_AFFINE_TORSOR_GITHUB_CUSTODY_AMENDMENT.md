# H116 affine-torsor GitHub artifact custody amendment

Protocol `H116-CHIRAL-FROBENIUS-AFFINE-TORSOR-GITHUB-CUSTODY-002` amends only
the execution transport for parent protocol
`H116-CHIRAL-FROBENIUS-AFFINE-TORSOR-001`.  It was filed before any modulus-4
producer result, collision statistic or class representative existed.  The
parent observable, population, controls, primary statistic, prediction and
decision rule are unchanged. [pcc:unverified]

## Why the transport is amended

The first trusted dispatch, GitHub run `46347997608`, stopped in the
credential-free generic build because its sparse checkout omitted an existing
GHS source closure.  PR #5826 repaired that infrastructure defect.  The second
dispatch, run `46350125965`, then passed the full build, including the exact
H116 producer, but AWS rejected the configured role at
`sts:AssumeRoleWithWebIdentity`.  Checkpoint, budget, pool, image, launch and
scientific steps were skipped.  Repository history identifies the deployed
trust subject as the pre-transfer `repo:aburan28/crypto:ref:refs/heads/main`,
whereas this repository now emits
`repo:isogeny-labs/crypto:ref:refs/heads/main`.  Neither failed run executed the
modulus-4 entry point. [pcc:unverified]

The CloudFormation template is already parameterized for the correct subject,
but changing the deployed trust anchor requires an authorized AWS operator.
This amendment does not alter IAM, request an OIDC token, reuse long-lived AWS
keys or bypass live budget controls for paid work.  Instead it moves this small
deterministic finite-group screen to a credential-free GitHub-hosted runner.
No AWS resource or paid experiment job is involved.

## Frozen source and independent oracle

The producer remains the exact first-pushed source at revision
`84a34d439f752977d376a0f5bade906f7254b552`:

```text
fbbb481d1cbb6a6686205d4fd194efd6dabb677b68738ecc4c9f6392b5d17fac  h116_affine_torsor_conjugacy.rs
e5b8e3e08ef1317d4f1f72bea433f3fb056e08bd2f8726d763f0d4d3fcfaee7a  CHIRAL_FROBENIUS_RETURN_PHASE_PROTOCOL.md
173e849ed53d461be492eb129e6d7ac18f5ee2eecf9dfbbfa46609af98cfce39  CHIRAL_FROBENIUS_AFFINE_TORSOR_LAUNCH.json
d5099c5bd74737a9cbb9dfcbef4b1d90ad76de9f572ec3d5a9ec484d1d2803d9  CHIRAL_FROBENIUS_AFFINE_TORSOR_SOURCE_GATE.md
```

A separate Python implementation independently enumerates the affine group,
checks inverses and quotient equivariance, constructs exact conjugacy classes,
recomputes every quotient-decorated signature and compares the complete parsed
result object:

```text
c3a41e66342356a7c7120fbce6f4538afa82ca2adec4f3eb2c02dc166fd39c44  h116_affine_torsor_verify.py
f7ab0cfc694477b5e39ecd7e1463c9874c6474ad9e5a81e355a64a6480960625  CHIRAL_FROBENIUS_AFFINE_TORSOR_GITHUB_LAUNCH.json
```

Before merge, only each implementation's classical modulus-2 self-test may
run.  The independent verifier's `--verify` path, like the Rust producer's
`--run` path, is a modulus-4 scientific entry point and remains unexecuted.

## Credential-free custody and replay

The manual workflow must run from `main` with only `contents: read` permission.
It has no `id-token` permission and no AWS credential, secret, budget, image or
cluster step.

1. A build job checks out the exact source revision, verifies all parent and
   amendment hashes, builds static x86-64 musl with Rust 1.100.0, runs only the
   two modulus-2 self-tests, records the binary hash and uploads a build
   artifact with an internal `SHA256SUMS`.
2. A result job downloads and hash-checks that artifact, runs the Rust producer
   twice, requires byte identity, runs the independent Python census and
   uploads every result, stdout/stderr and receipt with a second
   `SHA256SUMS`.
3. A separate replay job downloads both artifacts, checks both manifests, runs
   the producer a third time and the independent verifier a second time, and
   requires byte identity with both recorded outputs.

GitHub's artifact digest, internal file hashes, exact workflow/run identity and
all three jobs are retained for 30 days.  Wall time is transport diagnostics,
not a scientific comparison.  Deterministic operation counts remain separate.

## Unchanged decision rule and claim boundary

- `collided_signatures > 0`: retain the smallest canonical collision and mark
  `SUCCESSOR_SURVIVES`.
- `collided_signatures == 0`: mark `SUCCESSOR_REDUNDANT` and freeze the already
  preregistered unlabeled modulus-8 census.

Either outcome is retained.  This finite screen uses no scalar labels and does
not establish a finite-field invariant, decoder, ECDLP speedup or
subexponential algorithm. [pcc:unverified]

The first permissible modulus-4 execution under this amendment is the first
manual `main` dispatch after a merged commit contains this exact amendment,
launch manifest, independent verifier and the credential-free workflow with
their frozen hashes.
