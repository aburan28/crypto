# Native Rust PKM end-to-end measurement

Status: preparation only. No benchmark execution or performance observation
is recorded here. Preparation PR #5303 merged as
`21268755fa5c7b96895023b4db1420ac232766d0`; the native implementation landed
in PR #5283. The December 9 launcher continuation [PR #7497](https://github.com/isogeny-labs/crypto/pull/7497)
merged as `a78f9464fb28b4a3e2ca8404b1608f4f5ee292d5` at 06:33:23Z,
despite its earlier draft state and retained `do-not-merge` label. This session
did not mark it ready or request its merge. The measurement requirement is open.
Tracking-only PR #7492 was also merged
by repository automation before its source changes were published.

## December 9 continuation

Closure/status PR #7514 subsequently merged as
`94b2e6e788b02e5ae24b798e7010e47c4467a3dd` at 07:34:06Z. Its required
checks passed after merge; there was no actionable CI failure. The study
receipt and ledger entries survived unchanged, while the unfinished ACTIVE
line was dropped again. The [final closure receipt](followup-20261209/merge-7514.json)
records this readback. Its monitor is disabled, with no successor monitoring
chain. These final closure records are published for the next substantive PR;
they are not new measurements or an execution admission. [pcc:unverified]

The [merge follow-up](followup-20261209/merge-7497.json) records final head
`f2f0c725e5a78c3adc7ecf834dcd6bc5e9159b3e`, the exact merge and CI timing.
The Rust launcher and study evidence were unchanged by the main-branch merge.
All 15 Rust tests also passed in CI. Required `gate`, `size` and `artifacts`
jobs completed successfully after the merge; they were not green at merge.
The Iso Lab contracts job failed on a GHS frozen-source mismatch also present
on the base branch. Its two stale source hashes and the earlier failed run
are retained in the follow-up; the GHS contract was not rewritten. No build
or experiment job ran. The completed PR's scheduled monitor is disabled.
[pcc:unverified]

At `main` revision `075e92e4f620eae29f572eb304c9f9cff5a963c7`, all three
constructor records and ICV1/EC1 registrations are present. Their extracted
records are in [preparation-20261209/registered-curves.json](preparation-20261209/registered-curves.json).
The historical plans below remain byte-equal; their `registered: false`
fields describe the November instrument, not the current registry.

The continuation adds a shared Rust structural spec gate to the MCP adapter
and new task images. It accepts v2 policies without relabelling them as v1;
requires L2, integer rounds/warmup, a reference and exact method/parameter A/A
controls; and binds the installed gate binary to the image's build metadata.
Historical v1 images retain their prior path. V2 requests require an explicit
tested build. Native ECBench still decides full spec/panel validity and
measurement admission. Source, diagnostic-launch, owner, replay and isolation
checks remain in place.

Local validation: 15 Rust tests, strict all-target Clippy, Rust formatting,
shell/YAML checks and the existing MCP/remote contracts pass. The static x86-64
musl gate built with Rust 1.99.1 and accepted all three original study specs.
The first check exposed the wrapper's 8 KiB argument limit; reusing its output
directory variable reduced it to 7,917 bytes without increasing that limit.
The failed and passing logs are retained in [preparation-20261209/](preparation-20261209/).
No full task image or benchmark was built/launched. The prior ECBench binary
and cache did not survive into this fresh workspace; the old build/plan
receipts remain available. [pcc:unverified]

Reproduce the changed launch-tool checks from source commit
`ab99fd466eca458bdcab8d4c207b0059e45aacc7`:

```sh
cargo +1.99.1 test --locked --release --manifest-path taskq/deploy/eks-karpenter/mcp/Cargo.toml
cargo +1.100.1 clippy --locked --release --all-targets --manifest-path taskq/deploy/eks-karpenter/mcp/Cargo.toml -- -D warnings
cargo +1.99.1 build --locked --release --target x86_64-unknown-linux-musl --manifest-path taskq/deploy/eks-karpenter/mcp/Cargo.toml --bin isolab-ecbench-spec-gate
taskq/deploy/eks-karpenter/remote/test-contract.sh
```

Existing trusted-main budget run [48186947051](https://github.com/isogeny-labs/crypto/actions/runs/48186947051),
at `d16c17f0c91b949ed42e4aa59e1301fb0849500e`, again recorded AWS OIDC denial
on December 8. Its budget reads were skipped. This continuation inspected
that existing run and did not repeat credential probes. The current workspace
has no bound AWS identity/checkpoint credential, and the canonical protocol
skill remains vault ciphertext. The original deadline is expired and has
not been reset. See the [continuation receipt](preparation-20261209/receipt.json).
[pcc:unverified]

The immediate question is which of the merged native F4, quadratic-scan and
resultant-GCD backends minimizes the complete cold cost of solving one target
on the three historically selected degree-32 PKM instances. The three specs
are prospective diagnostic inputs, not frozen protocols. The earlier reported
3.695x factor-base comparison is separate evidence, not a gain from PR #5283.

## Comparison and boundary

Each spec selects one historical curve with a 13-bit field by its original constructor
seed, then creates eight fresh public single-target workloads. The solver
does not receive a planted logarithm. The native planner must confirm the
historical curve identity, and registration must be completed before any new
result is cited. Selection was originally based on equal factor-base size;
this panel cannot support a scaling or current `vs_rho` claim.

| Input | Choice |
| --- | --- |
| Curve constructor seeds | 20261185, 20261221, 20261276 |
| Public-target seed | 2026112701 |
| Algorithm seed | 2026112702, paired across arms |
| Interval base | `prime-abscissa:below=32` |
| Degree-32 base | `prime-isogeny:t=5,seed=5,aux=ordinary` |
| Expected historical size | 18 lifting abscissae for both bases; verify before qualification |
| Backends | `pkm-semaev:m=2,engine=f4`, `engine=scan`, `engine=resgcd` |
| Common controls | chain mode, degree cap 8, walk targets, incremental Gaussian elimination, 1,000 relation trials |
| Reference | native `rho.negation` on each same public target |
| A/A | identical duplicate of `velu-scan` |
| Measurement | one warmup, six measured rounds, alternating arm order, required L2 |
| Timeout | 60 seconds per complete execution; no per-solver wall cutoff |

There are eight arms per spec: six IC combinations, rho, and the duplicate
scan. Across all three specs, plan 1,152 measured executions and 192 warmups.
Preserve failures, timeouts and partial sessions. Do not replace targets,
drop slow arms, tune parameters, or restart with a new seed after observing
data. Exhaustion is an outcome, not permission to silently increase a cap.

The primary boundary is `cold_end_to_end`: factor-base construction (including
auxiliary-curve search), oracle setup, all successful and unsuccessful relation
trials, matrix work, recovery, and internal scalar verification. Keep the
separate online window and phase costs as secondary diagnostics. Curve/target
construction belongs to the specified workload, outside the solve window.
Every returned scalar must satisfy `[k]G = Q`, and every deterministic record
must pass a full native replay.

Report per-curve mean S, the native generic floor, the ratio to matched rho,
and paired ratios of totals with intervals. Report wall median/minimum and
A/A spread only after L2 admission; a difference within the measured noise
floor is unresolved. Apply the repository's 0, 0.1 and 1 GAE pricing band to
unpriced work on every arm, including rho, and retain peak RSS. No arm is
ranked from incomplete runs or missing counters.

The primary contrast is `velu-scan` against `velu-f4` separately on each curve.
A positive primary result requires complete, replayed pairs on all three
curves, an upper 95% paired ratio bound below one on each, no ordering reversal
in the pricing band, and any wall difference outside the A/A noise floor.
The resultant-GCD and interval contrasts are secondary exploratory readings;
report every contrast and do not select a favorable one as a new primary.
This design alone does not qualify a globally fastest backend.

The existing PKM counters were corrected by PR #5283. Old versus new GAE
numbers alone cannot attribute a gain to its arithmetic changes. A separate
before/after comparison must bind baseline
`73266d27a75e3b1c294c12fa6e0285e16027ff82` and candidate merge
`addead2953bbe8b637351a0220f32a4e8a3d84d0`, use matching instrumentation, and
retain identical-output checks. Native `ecbench compare --b-dir` supports
paired count comparisons but deliberately refuses cross-session wall claims.
The present backend panel will not be represented as that patch comparison
or as qualification against every external rootfinder.

## Local instrument check

The native release build completed, and all three specs were accepted by
`ecbench plan --doc`. Each reproduced its intended historical curve, eight
public workloads, 384 measured execution slots and 64 warmup slots. Every
workload/round has eight arms sharing one algorithm seed. The binary SHA-256 is
`e5a99edc17710b0eb597d2a06b11e4497e7f82e79cee2d0dd0efd3d98fb8e5cd`.
The build command, toolchain, complete schedules and hashes are retained in
[local-validation.json](local-validation.json) and [plans/](plans/).
[pcc:unverified]

The November planner reported `registered: false` for all three curves, with
no EC1 representation binding. Current registrations are recorded above;
recheck the exact next execution instrument before freezing or citing results.
These local glibc/Rust 1.98 checks are preparation, not an admitted musl task
image, solver run, isolation result, or performance observation.
[pcc:unverified]

## Current launch blockers

The read-only budget workflow at
[run 46072715236](https://github.com/isogeny-labs/crypto/actions/runs/46072715236)
used trusted `main` revision `e2bd589690231236954267e3228b1b4395e3894a`.
The existing role was configured, but AWS denied
`sts:AssumeRoleWithWebIdentity` at 2026-11-27T21:49:11Z. Budget reads were
skipped; `launch_admitted` and `aws_compute_started` are false. The extracted
non-secret receipts are in [access/](access/). Their ZIP SHA-256 is
`428a39774d0e4ea6dcf5398d40c21a8ad8d1b2f83ccb49de68b2eedcef5d4604`, matching
GitHub's artifact digest. [pcc:unverified]

The failed role is
`arn:aws:iam::104186811093:role/isolab-remote-launcher-GitHubRole-FaCZneVBkF6D`,
session `isolab-budget-46072715236`. The error alone does not establish which
IAM/OIDC condition rejected it; an administrator must inspect the existing
trust configuration and audit trail. [pcc:unverified]

The local `scripts/checkpoint.sh gate` also returned exit 1: no AWS profile
`ecc-challenges-new`, no `CHECKPOINT_UPLOAD_TOKEN`, and no configured token
file. The exact output and input-note digest are retained in
[access/checkpoint-gate.json](access/checkpoint-gate.json) and
[access/checkpoint-gate.txt](access/checkpoint-gate.txt). No S3 checkpoint was
created. The pre-existing resume-file state was restored after this check.
[pcc:unverified]

The current workspace has no bound AWS identity or checkpoint upload token.
An existing authenticated Iso Lab host/role, or an administrator's repair of
the configured GitHub OIDC trust, is required. No identity, trust policy,
resource quota, or branch protection was changed.

The source-checkpoint tool now accepts v2. The continuation supplies native
v2 structural validation for MCP and newly built task images; review/deployment
and exact source/image qualification remain before submission. These specs
retain v2 diagnostic policy. Do not relabel them as historical v1 reproduction.

The canonical `experiment-protocol` skill, schema and checker in the connected
`isogeny-labs/crypto-autoresearcher` repository are vault ciphertext in this
environment, with no vault key bound. The plaintext `VAULT.md` documents the
normal authorized unlock route. Until the canonical instructions and checker
are available, this design remains a draft and has no fabricated
`experiment.protocol/v1` freeze receipt.

## Proposed resource envelope

Use the existing Iso Lab x86 L2 Spot lane, one job at a time, four guaranteed
benchmark CPUs, at most 16 GiB pod memory, and the existing c8a.2xlarge worker
class. The native runner sets `RAYON_NUM_THREADS=1` and `OMP_NUM_THREADS=1` for
each measured child. Cap each of the three jobs at 4,800 seconds; zero retries/restores.
Proposed total ceiling: USD 10, including builds, queue/idle capacity, failures,
storage and transfer, subject to the existing USD 200 daily and USD 1,000
monthly shared allowances. Remaining account and lane budget is currently
unknown, so no cloud build or benchmark is admitted. The proposed original
absolute deadline was 2026-11-28T04:00:00Z and is expired. No new launch window
is authorized by this receipt. A changed deadline requires a recorded protocol
amendment, retaining the USD 10 ceiling, concurrency one and zero retries.

## Resume sequence

1. Retain the completed November build and plan receipts. Use the existing
   native constructor/ICV1/EC1 registrations, choose and publish the exact next
   execution source, and build/plan that instrument before freeze. The earlier
   binary/cache is absent here. Planning supplies no performance observation.
2. Resolve the authenticated route and read current budget, reserved/charged
   lane spend, existing jobs, live pool limits and quota. Resolve v2 launch
   deployment without weakening L2, A/A, replay or source/image identity.
3. With the canonical protocol tool available, validate and freeze this design
   before data, recording a prospective deadline amendment. Publish the full
   source/spec/protocol/launch closure, then pass
   `scripts/checkpoint.sh gate` and retain a matching S3 readback.
4. Build from the published source without AWS credentials; use the trusted
   publisher and digest-pinned image. Submit once per spec within the original
   envelope. Capture build, workflow, source, binary, job and pod identities.
5. Download and hash-check complete sessions. Run native `verify --replay-all`,
   `compare`, `table`, `band` and `resources`; retain rejected runs. Produce the
   experiment export, report/figures and benchmark/dashboard evidence before
   making any performance claim. Keep the measurement continuation draft until
   this work is complete; a preparation merge is not a measurement result.

## Requirements and evidence

| Requirement | Current evidence / missing work |
| --- | --- |
| Rust production integration | merged PR #5283; prior affected-module tests retained in the November 27 session log |
| Complete cold pipeline | prospective native `ic.pipeline` specs in this directory |
| Matched targets and noise control | common target/algorithm seeds, six rounds, duplicate scan arm |
| Exact build and native planning | November release build and plans accepted; [receipt](local-validation.json); current registry is populated, next exact instrument build/plan remains |
| Native v2 launch preparation | local Rust gate/MCP/transport checks pass; review, deployment and task-image qualification remain |
| Checkpoint and admission | blocked; fresh OIDC failure and unknown budget recorded above |
| Measured e2e result and full replay | not run |
| Patch-specific speedup | not measured; corrected accounting requires matched controls |
| Fastest external-backend qualification | remains open as a separate requirement |
