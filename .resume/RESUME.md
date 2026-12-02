# Resume: LFD prime-field coupled divisors v2

## Goal

Determine whether jointly constructed prime-field elliptic-curve functions
whose four internal degree-two divisors cancel reduce total charged cost per
independent verified relation by at least 20 percent against matched S3,
direct-function, and degree-one baselines.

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

No natural v2 target has run. The prior planted development calls remain
calibration only. Native msolve, Magma, and Singular are absent, so a positive
fastest-solver claim additionally requires a separately verified same-input
external-control receipt.

The only workflow dispatch was run `46973945733` at metadata revision
`5f3cf13496c9dec5f7d5c4c26f532c412cd19b77`. Contracts and the exact static
build passed. The experiment job validated the exact immutable GitHub OIDC
subject, then AWS denied `AssumeRoleWithWebIdentity` before checkpoint,
admission, publication, request construction, or launch. No Job or Pod exists,
no AWS scientific compute spend was incurred, and the 2,480 seconds of hosted
pre-launch job time are retained. The outcome is recorded in
`research/lfd_pf_coupled_divisors_20261202/results/prelaunch.json`.

## Execution

The frozen route is one digest-pinned
`isolab.eks.command-request/v1` Job with zero retries, CPU 4, memory 16 GiB,
`m8a.2xlarge`, L2 isolation, and 1,800 seconds. The scientific process is
pinned to one allowed CPU. The workflow checkpoints exact metadata and
instrument closures through GitHub OIDC, checks budget and pool headroom,
retains partial failures, and admits wall evidence only through a receipt
binding the request, manifest, Job/Pod, image, binary, protocol, and raw hashes.

## Next steps

1. Have an authorized AWS operator deploy and read back trigger-role trust for
   `repo:isogeny-labs@347052081/crypto@1221029056:ref:refs/heads/main`.
2. Do not automatically retry run `46973945733`; preserve the frozen zero-retry
   rule and obtain an explicit protocol-authorized continuation first.
3. If a later scientific attempt is authorized, retain its raw/admission/replay
   evidence, independently verify it, and commit every outcome.
4. Update the report with per-size scaling, costs, uncertainty, A/A noise,
   matrix telemetry, external-control status, and the S59 decision. Until then,
   the measured gate is unresolved and S59 remains prohibited.

## Stop and success conditions

Each attempt stops at 250 ms, degree 8, 100,000 critical pairs, 250,000
symbolic monomials, or 100,000,000 conservative matrix entries. Charge every
retry, failure, startup, setup, and verifier rejection. Success requires one
candidate to clear the observed 0.80 ratio and Bonferroni upper-bound gate at
all three sizes, agreeing counted work, nonzero rank, no invalid/censored
candidate cells, no worse timeout/resource/memory behavior, native L2
admission, and the required external control. Otherwise retain the exact
negative or inconclusive result and do not attempt S59.
