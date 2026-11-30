# P-192 tangent-run capacity preflight

This is a planning calculation from already accepted predecessor evidence.  It
does not evaluate a tangent, classify a new residual, or supply a scientific
result.  Its purpose is to test whether the frozen one-CPU resource envelope is
plausibly large enough before checkpoint admission.

## Exact workload ceiling

The frozen schedule has 1,536 source points and at most one admitted tangent
row per source after duplicate-line suppression.  Consequently it performs at
most 1,536 Khuri--Makdisi checks and maps at most 3,072 residual point
occurrences.  The producer and deterministic replay each have a 7,200-second
limit; the checker has its own 7,200-second limit.  These are process limits,
not a shared cumulative allowance.

## Accepted predecessor measurements

The accepted conic run at
`../p192_quartic_conic_expansion_20261129/evidence/replay-20261129-v2/`
records:

| Existing stage | Producer wall (s) | Replay wall (s) | Fixed work |
|---|---:|---:|---:|
| actual KM checks | 199.683000 | 173.560900 | 512 relations |
| map and P-192 checks | 24.737767 | 28.066409 | 1,536 residual points |
| full worker | 236.211286 | 212.304092 | accepted conic schedule |

The slower KM observation is `0.390005859375` seconds per relation.  Linear
charging of that rate to the tangent workload ceiling gives `599.049` seconds
for 1,536 KM checks.  A deliberately pessimistic three-times multiplier for
the tangent worker's arbitrary-coordinate jets gives `1,797.147` seconds.

The slower accepted map observation is `0.018272401693` seconds per residual
point.  Charging it to the 3,072-point ceiling gives `56.132818` seconds.
Adding a separate 600-second planning reserve for input setup, tangent
classification, sparse elimination, controls and serialization yields
`2,453.279818` seconds for either producer invocation.  This is 34.1% of the
7,200-second worker cap, leaving a factor of 2.93 headroom.  The 600-second
reserve is an explicit planning allowance, not a measured upper bound or a
performance claim.

The accepted conic run's largest worker RSS was 57,372 KiB and its largest
strict-build RSS was 459,200 KiB.  Both are below the frozen 1,048,576-KiB
virtual-memory cap.  Current tangent producer and checker also compile from the
wrapper's exact copied evidence layout under the same strict flags; their
scientific wall/RSS values remain unmeasured until admission.

## Decision

No resource-envelope change is justified before the first run.  Keep the
frozen one-CPU, 1-GiB, 600-second-build and 7,200-second-worker limits.  Report
actual build, producer, checker and replay costs without replacing them by this
projection.  A timeout, memory failure or large deviation is retained as the
bounded outcome and is not automatically retried.

The fixed EKS transport adds a 6,600-second aggregate Job deadline.  It asks
Kubernetes for two CPUs because the standard pool contract rejects a one-CPU
pod, while the static resource wrapper pins each producer/checker invocation to
one allowed CPU.  This scheduler reservation is reported separately from the
one-CPU functional observations.  The aggregate deadline covers two projected
producer invocations plus the separate checker and transport margin; exceeding
it is retained as the one bounded infrastructure outcome, never retried.

The mandatory checkpoint gate remains independent of this capacity decision.
This preflight does not authorize a local run without a successful official
checkpoint or a task-scoped owner waiver.
