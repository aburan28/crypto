# Resume: LFD prime-field coupled divisors v2

## Goal

Determine whether jointly constructed prime-field elliptic-curve functions
whose four internal degree-two divisors cancel reduce total charged cost per
independent verified relation by at least 20 percent against matched S3,
direct-function, and degree-one baselines. [pcc:unverified]

## Frozen instrument

The authoritative machine protocol is
`research/lfd_pf_coupled_divisors_20261202/protocol.json`. Version 2 was
prospectively amended and frozen before any natural target ran:

- canonical protocol SHA-256:
  `411e4572dd215500dd56948dbdc56040c49c53d266a2c1b176bf8e81a13a0227`;
- published instrument commit:
  `ea4004e1315fbad4264fcea2e5f89f181d0bb074`;
- analysis-script SHA-256:
  `d2a3ef9ecd434f6ecfb867a3682eb9c9d66ffb48afd789a61cb862f4009cc61f`;
- freeze time: `2026-12-02T21:07:10Z`;
- amendment: `pre-data-l2-floor-and-memory-fit-20261202`.

Every arm pins the same instrument commit and exact Rust 1.99.1 locked static
build. The later metadata commit carries the frozen protocol, workflow, and
deployment package.

## State

The runner contains six matched arms, the interleaved natural-target A/A
control, durable fresh-process records, complete cost accounting, same-input
msolve export, independent raw reconstruction, relation replay, and rank
updates modulo `N`. Witness recovery restricts the experiment to the declared
open-support locus and checks oriented incidences, exact pole orders, divisor
curve membership, signed replay, squarefree internal support, and all support
disjointness conditions.

Local qualification completed:

- exact Rust 1.99.1 locked no-default-feature example check passed;
- all 8 coupled-divisor module tests passed (8,584 unrelated tests filtered);
- protocol schema/lint passed with zero findings;
- Rust formatting and `git diff --check` passed;
- workflow YAML parsed;
- fixed-run contract and CPU/memory/instance tamper tests passed.

No native-L2 natural v2 target has run. Native msolve, Magma, and Singular are
absent, so a positive fastest-solver claim additionally requires a separately
verified same-input external-control receipt. [pcc:unverified]

The only workflow dispatch was run `46973945733` at metadata revision
`5f3cf13496c9dec5f7d5c4c26f532c412cd19b77`. Contracts and the exact static
build passed. The experiment job validated the exact immutable GitHub OIDC
subject, then AWS denied `AssumeRoleWithWebIdentity` before checkpoint,
admission, publication, request construction, or launch. No Job or Pod exists,
no AWS scientific compute spend was incurred, and the 2,480 seconds of hosted
pre-launch job time are retained. The outcome is recorded in
`research/lfd_pf_coupled_divisors_20261202/results/prelaunch.json`.

With AWS unavailable, a separate local-L0 diagnostic was frozen before data in
`LOCAL-DIAGNOSTIC.md` and executed exactly once. It retained 1,800 rows over
all nine curves: 1,296 symbolic-workspace resource stops and 504 timeouts, with
zero relations, zero rank, zero child failures, and zero invalid relations.
Independent raw reconstruction passed all 936 expected target-arm cells and
1,800 rank decisions. [pcc:unverified]

A post-run audit found that the binary was compiled from checkout `60778cee78`,
not exact instrument revision `ea4004e1`, despite embedding the latter string.
The benchmark-specific code and lockfile matched, but the shared F4/root solver
included intervening root-RNG accounting observers. The panel is therefore a
source-drifted L0 diagnostic only; its analyser's false candidate gates and
`engineering_gate=fail` have no frozen-protocol standing. Exact details are in
`local-l0-20261202/source-custody.json`.

## Execution

The frozen route is one digest-pinned
`isolab.eks.command-request/v1` Job with zero retries, CPU 4, memory 16 GiB,
`m8a.2xlarge`, L2 isolation, and 1,800 seconds. The scientific process is
pinned to one allowed CPU. The workflow checkpoints exact metadata and
instrument closures through GitHub OIDC, checks budget and pool headroom,
retains partial failures, and admits wall evidence only through a receipt
binding the request, manifest, Job/Pod, image, binary, protocol, and raw hashes.

The completed local route used the same protocol and benchmark-specific code,
Rust 1.99.1 GNU release binary, one CPU, measurement class
`local-isolated-l0`, and run ID `local-l0-20261202T223118Z`. Its raw SHA-256 is
`83fef4c4260d68ae50959145a243917f189f8f593b2d19029f87e2a92ba59411`.

## Next steps

1. Review the published local raw data, failures, replay, summary, cost
   accounting, and report in evidence PR #6659; tracking-only PR #6650 merged
   before the evidence commit.
2. Do not rerun or tune the observed panel. Exact frozen-instrument measurement
   remains unexecuted; any future attempt needs corrected source binding and a
   new preregistration.
3. Do not automatically retry native run `46973945733`. A future L2 attempt is
   separate work requiring restored infrastructure and explicit authorization.
4. Do not attempt S59 or make a fastest-solver or end-to-end DLP claim from the
   L0 data.

## Stop and success conditions

Each attempt stops at 250 ms, degree 8, 100,000 critical pairs, 250,000
symbolic monomials, or 100,000,000 conservative matrix entries. Charge every
retry, failure, startup, setup, and verifier rejection. Success requires one
candidate to clear the observed 0.80 ratio and Bonferroni upper-bound gate at
all three sizes, agreeing counted work, nonzero rank, no invalid/censored
candidate cells, no worse timeout/resource/memory behavior, native L2
admission, and the required external control. Otherwise retain the exact
negative or inconclusive result and do not attempt S59.

---

# Resume: p31 rootfinding GPU batch 50x qualification

## Goal

Measure and optimize the complete point-decomposition index-calculus method on
the frozen real p31 curve until the versioned candidate reaches at least 50x
over legacy MITM, or retain the exact measured blocker. The acceptance budget
is 7.21146 ms median `method_call_wall_ns`, with the same independently
verified public target and every algorithm phase inside the ecbench method
interval. [pcc:unverified]

## Lead / hypothesis

`rootfind-gpu-batch-v1` combines a 1024-target explicit CUDA batch, device-built
`m=3` pairs, exact CPU confirmation, full-sweep/post-hit accounting, and
`incremental-gauss-echelon`. Instrument commit:
`afac36c8f4f5fc889612253e8ad5673e08720084`.

## Spec

The authoritative prospective protocol is
`research/rootfind_50x_20261204/protocol-v2.json`, SHA-256
`33c1f4f582fdf2c481acddb9cccd7f498778f90ae77a430f8e4f0157d4dc9843`,
frozen at `2026-12-04T02:57:33Z` before affected data. It supersedes an
unexecuted v1 whose launcher archived filing HEAD instead of the named
instrument commit. V2 reads the one common arm commit and uploads exactly its
`git archive`.

## State and evidence

- Draft PR: https://github.com/isogeny-labs/crypto/pull/6733.
- The versioned oracle is integrated in `ic bench` and ecbench. Host worker
  correctness passed all eight focused batch-pipeline tests; no CUDA p31 timing
  has run.
- Native `ecbench plan` accepted the frozen curve/target and four arms:
  spec `ECS1he05dae3c7da4`, workload `W1b7e81d14e4e`, target
  `(0x14120aba,0x15b9d82a)`, 44 executions (one warmup plus ten balanced
  measured rounds per arm).
- Publication receipt:
  `research/rootfind_50x_20261204/publication-receipt-v2.json`.
- This local machine has no NVIDIA device or nvcc. The prospective RunPod
  route can produce shared-pod L0 engineering evidence; an accepted performance
  promotion still requires L2 or stronger isolation.
- Checkpoint custody is blocked before launch. Local upload has no token or AWS
  identity. GitHub run `47256362552` confirmed the repository checkpoint token
  is empty; run `47256489550` used the established artifact-key fallback, but
  S3 rejected that key as nonexistent. No pod, spend or affected timing exists.

## Exact next actions

1. Renew/provide the scoped checkpoint upload token (or repair the authorized
   artifact-bucket identity), then run `scripts/checkpoint.sh push` and
   `scripts/checkpoint.sh gate` from `/workspace/crypto`; do not launch if the
   gate fails.
2. Read live RunPod balance/capacity without creating a pod. Reconcile the USD
   3.00 ceiling, one-pod limit, zero retry allowance, and any other active pods.
3. If admitted, run exactly
   `bash research/rootfind_50x_20261204/launch.sh`. It initializes benchrec,
   creates at most one secure A100 80GB pod, builds the pinned source, runs all
   arms, fetches hash-checked output, and deletes the pod on every exit path.
4. Preserve every row and failure; independently verify/replay the complete
   record stream, compute paired ratios and A/A bounds, add required SVG/PNG/PDF
   research visuals and benchmark entry, then continue optimization if either
   50x or 7.21146 ms is missed.

## Runs in flight

None. No paid pod or affected timing has started.

## Stop and success conditions

Maximum paid amount USD 3.00, one A100 pod, 3,600-second job deadline, zero
retries. Stop before creation if live balance/capacity/other reservations are
unknown or insufficient. Abort and retain output on non-CUDA backend, worker
test failure, source/hash mismatch, missing counters, failed target
verification, timeout, or censored row. Process launch and reusable CUDA
context startup are outside both arms' ecbench method intervals but the context
start is reported separately; do not call it part of the 50x method result.
