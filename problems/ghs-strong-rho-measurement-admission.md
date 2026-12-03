# GHS strong-rho frontier remeasurement lacks execution admission

- **Status:** open
- **Kind:** access/tool limit; experimental admission gap
- **Affected work:** [strong-rho protocol](../research/quartic_ghs_strong_rho_20261114/PROTOCOL.md), [round-A amendment](../research/quartic_ghs_strong_rho_20261114/ROUND_A.md), [frontier report](../research/ecbench_e2e_frontier_20261031/REPORT.md)
- **Next action owner:** authorized IsoLab budget/pool operator; experiment executor after every preflight gate passes
- **Last updated:** 2026-11-30

## Problem

The preregistered matched strong-rho panel for the restricted GHS-weak
`E0/F_{q^3}` family cannot yet be submitted because the current managed
runtime has no AWS/checkpoint identity, live account-budget headroom is
unknown, and the available GitHub/launcher roles cannot perform the mandatory
all-tenant pool check.

The unchanged scientific workload covers q = 4,051 through 4,194,271, three
instance seeds, five primary repetitions per seed through q = 262,111 and
three thereafter, with `strong-b8` primary plus the frozen width and old-rho
diagnostics. Round A changes only the high/top active deadlines. The original
acceptance criterion remains a complete, admitted, same-target, cold
IC/strong-rho comparison across all eleven sizes and all three native-work
weights.

Round B now prospectively specializes cubic-field squaring from six to five
base-field products. Its deterministic `q=223` producer control preserved the
walk and removed exactly one `fq_mul` per `f3_sq`, but no profile, isolated
timing, complete grid, or independent admission exists `[pcc:unverified]`.
The Round A launch plumbing remains source-hash-bound to the older comparator;
it must not be silently reused for Round B.

## Evidence and uncertainty

- **Observed:** on 2026-11-14, `aws sts get-caller-identity` in the selected
  cloud runtime returned `Unable to locate credentials`; no checkpoint upload
  token or configured checkpoint profile was present. No build or Job was
  submitted. [pcc:unverified]
- **Observed:** on 2026-11-18, checkpoint push/gate again exited 1 in the
  selected runtime because it had no configured profile, upload token, or
  token file. The Round B profile and benchmark were not run. The exact
  refusal is retained in `research/quartic_ghs_strong_rho_20261114/round-b/`.
  [pcc:unverified]
- **Observed:** the deployed GitHub OIDC trigger policy in
  `taskq/deploy/eks-karpenter/remote/bridge.yaml` permits the publisher,
  CodeBuild request bridge, and selected S3 receipts, but not AWS Budgets
  readback. The launcher EKS group is a namespace submitter and cannot list
  all Nodes and all-namespace Pods required by `scripts/isolab_pool_check.sh`.
  [pcc:unverified]
- **Observed:** on 2026-11-19, the frontier branch still had no AWS identity,
  `kubectl`, registered IsoLab MCP server, or checkpoint transport. The
  checkpoint gate exited 1 and the live pool check exited 3 before reading the
  cluster. No build or Job was submitted. The exact receipt is in
  `research/ghs_frontier_3_7_20261119/eks_admission/`. [pcc:unverified]
- **Observed:** on 2026-11-30, owner-authorized main-branch budget run
  [46354437179](https://github.com/isogeny-labs/crypto/actions/runs/46354437179)
  and source-checkpoint run
  [46354440374](https://github.com/isogeny-labs/crypto/actions/runs/46354440374)
  both reached GitHub OIDC issuance but AWS rejected
  `sts:AssumeRoleWithWebIdentity`. Budget reads and checkpoint upload were
  skipped; no image or EKS Job was created. The exact bounded outcome is in
  `research/ghs_frontier_3_7_20261119/ws5_matched_ghs/q223_eks_admission_20261130/`.
  [pcc:unverified]
- **Observed correction:** the current GitHub repository OIDC configuration
  uses immutable subjects. Its API readback gives prefix
  `repo:isogeny-labs@347052081/crypto@1221029056`; therefore the main-branch
  subject to bind is
  `repo:isogeny-labs@347052081/crypto@1221029056:ref:refs/heads/main`, not the
  mutable-name form proposed in the 2026-11-29 handoff. The prior deployed AWS
  trust readback still names `repo:aburan28/crypto:ref:refs/heads/main`; the
  present runtime has no AWS identity with which to update or re-read it.
- **Implemented, not deployed:** PR #5843 narrows the checked-in trigger-role
  addition to `budgets:ViewBudget` on the two named daily budgets and the one
  named monthly budget. It also gives `isolab:submitters` only the read-only
  all-namespace Pod/Node and `isolab` ResourceQuota reads consumed by
  `scripts/isolab_pool_check.sh`. The contract test passes locally; no live IAM
  policy or Kubernetes RBAC readback exists yet. [pcc:unverified]
- **Observed:** the latest main-branch manual IsoLab workflow dispatch,
  GitHub run 44374607134 at `ad2a014c...`, failed in the `contracts` job's
  artifact hydration; build and experiment jobs were skipped. Open PR #4695
  adds read-only budget telemetry and draft PR #4705 changes per-job artifact
  hydration, but neither is merged. [pcc:unverified]
- **Implementation gap:** the current exact-source GitHub workflow builds the
  audited ECBench payload, while the standalone GHS path uses a standard
  command Job whose wall time is diagnostic. The R67–R83 plan requires L2 wall
  admission but names `cpu-spot`; the maintained audited L2 path uses
  `cpu-l2-spot`. Integrate the GHS driver with ECBench or add an equivalent
  reviewed custom-binary L2 contract, then amend the pool binding before
  freezing the run. [pcc:unverified]
- **Implemented control, not admission:** the V2 ECBench record now carries
  checked `method_call + parent_audit` and `process_wall + parent_audit`
  ledgers. The matched package freezes an 11-file source closure, exact
  native-work mapping, 33-cell/600-triple calibration contract, and a
  ten-receipt operator-preflight census. Its empty template is refused and the
  implementation contract says `launch_ready=false`. No executable split
  runner, authorized operator receipt, binary/image digest, or measurement was
  produced. [pcc:unverified]
- **Derived or proved:** no mathematical obstruction and no performance result
  is established by these access failures.
- **Suspected explanation:** the selected runtime intentionally exposes no
  account identity or cluster-wide operator capability. This is an access
  boundary, not a failed experiment.
- **Missing capability:** an approved operator receipt with current daily and
  monthly budget balances, all-tenant pool/quota state, and a usable
  checkpoint transport; followed by a digest-pinned custom image and raw-result
  read access.
- **What this evidence does not establish:** it does not overturn or strengthen
  the historical N4/N4-v2 frontier, measure the new rho implementation, prove
  capacity absence, or authorize a different backend or accounting rule.

## What would unblock it

- [ ] An authorized identity records account `104186811093`, region
  `us-east-2`, both USD 200 daily-budget readbacks, the USD 1,000 monthly
  readback, their telemetry timestamps, charged/reserved spend, and at least
  the frozen USD 5 unreserved experiment headroom.
- [ ] An authorized AWS operator updates CloudFormation stack
  `isolab-remote-launcher` parameter `GitHubSubject` to
  `repo:isogeny-labs@347052081/crypto@1221029056:ref:refs/heads/main`, reads
  back the exact `GitHubRole` trust policy, and reruns both no-compute probes.
  Keep the exact repository and branch restriction; do not introduce a
  wildcard to make role assumption pass.
- [ ] The same launch window records a successful
  `scripts/isolab_pool_check.sh --cpu 8 --memory 8Gi --pool cpu-spot`
  receipt using all Nodes and all-namespace Pods, plus namespace quota and
  active Job inventory. Repeat it before each two-Job wave.
- [ ] `scripts/checkpoint.sh gate` passes for the pushed result branch, and
  `check-experiment-git` accepts every launch input at the exact GitHub
  revision.
- [ ] A custom image is published by digest with the pinned scientific-source
  hashes, and an authorized result reader can retrieve every raw object and
  verify `SHA256SUMS`. If Round B is selected as the stronger comparator, its
  new source hash, image, requests, and validation expectations must replace
  the Round A bindings prospectively; do not mix revisions.
- [ ] The isolated worker-scaling lane has an implemented audited L2 execution
  route and its own finite all-attempt ceiling. The existing USD 5 M3 ceiling
  does not silently authorize the separate 180-call scaling panel.

These conditions admit a launch; they do not admit a performance conclusion.
Correctness, repetition, calibration, rho-step, replay, independent-validator,
PCC, benchmark-record, and leaderboard gates remain downstream.

## Next discriminating step

- **Action or proof obligation:** run the read-only identity, budget, quota,
  pool, and active-Job preflight from an approved IsoLab operator context.
- **Inputs and controls:** the exact pushed round-A revision, the next wave's
  8-vCPU/8-GiB concurrent request (16-vCPU/16-GiB total across four Jobs),
  current cost-control policy, and the existing all-tenant pool-check script.
- **Execution limits and stop condition:** read-only; stop before image build or
  Job creation on the first absent permission, stale/unknown budget balance,
  insufficient headroom, pool conflict, source mismatch, or checkpoint
  failure.
- **Outcomes and next actions:** a complete passing receipt permits the
  separately reviewed image/request round; a permission failure keeps this
  access blocker open; insufficient headroom waits for a later window; a
  later capacity or Job failure is retained as infrastructure evidence and
  consumes the frozen all-attempt ceiling.
- **Recheck trigger:** an authorized operator identity or complete signed
  preflight receipt becomes available.

## Resolution and history

Unresolved. Opened 2026-11-14 after the implementation/protocol PR merged and
the selected runtime's read-only access checks failed. Updated 2026-11-18 with
the prospective five-product Round B candidate and a second checkpoint
refusal. Updated 2026-11-19 with the exact current route audit, main-workflow
failure, and standalone-command versus L2-contract gap. This record neither
launches the panel nor changes the historical frontier. Updated 2026-11-29
with the source-bound V2 accounting/calibration contract and explicit expected
preflight refusal; operator admission and the executable split runner remain
open. Updated 2026-11-30 after the repeated no-compute preflight isolated the
current immutable GitHub subject and confirmed that AWS trust repair still
requires an authorized operator identity. PR #5843 prepares the missing fixed
budget permission and all-tenant read-only capacity RBAC without claiming that
either has been deployed.
