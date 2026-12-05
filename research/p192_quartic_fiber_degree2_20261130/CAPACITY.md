# Capacity declaration

## Workload

The scientific unit is one fixed census of 225 complete degree-six fibers.
Each fiber performs two resultants after one shared denominator resultant,
squarefree and saturation checks, complete factorization through degree six,
and per-factor Frobenius checks. Every quadratic place adds two extension-map
evaluations, one trace and P-192 subgroup checks. No work is stopped early for
positive or negative yield.

The retained 4-fiber closed-map fixture and the prior 225 rational-x-fiber
enumeration establish functionality only. They are not measurements for this
new complete-factor workload.

## Envelope

- Worker: one pinned x86-64 CPU; request two vCPUs only to obtain one stable
  schedulable CPU.
- Memory: 1 GiB hard address-space limit.
- EKS Job aggregate timeout: 7,200 seconds.
- Producer, checker and replay each retain a 7,200-second inner guard; the
  aggregate Job deadline is authoritative and can terminate a later stage.
- Attempts: one; zero scientific retry.
- Expected output: under 4 MiB (225 degree-six fibers plus factor witnesses).

All compile, producer, checker and replay wall/user/system/RSS receipts are
retained. Producer named-stage wall and CPU microseconds are retained
separately. The predecessor's setup cost is not amortized to zero; this census
reports its own full cost and makes no full-pipeline cost claim.

## Admission

The run is eligible only after the EKS runner has an immutable Git checkpoint,
incremental S3 custody and successful exact-subject GitHub OIDC trust readback.
The currently rejected subject is
`repo:isogeny-labs@347052081/crypto@1221029056:ref:refs/heads/main` for role
`arn:aws:iam::104186811093:role/isolab-remote-launcher-GitHubRole-FaCZneVBkF6D`.
Until repaired, local activity is limited to builds and zero-source controls.
