# Resume: native Rust rootfinder end-to-end measurement

## Goal
Measure the complete cold native Rust PKM pipeline requested by the user,
retaining failures, matched controls, replay and source identities.

## Lead / hypothesis
The rootfinder implementation landed in PR #5283. Compare native F4, scan and
resultant-GCD on the original degree-32 and interval bases. The archived
3.695x factor-base result is not a performance measurement of this patch.

## Spec
Retain all three original v2 specs, eight targets per curve, one warmup and
six measured rounds. Source/spec publication was
62a79cf21f43657aed7ca5c20d3400ee67bdee6c. PR #5303 merged preparation as
21268755fa5c7b96895023b4db1420ac232766d0. There is no frozen canonical protocol
and no experiment may launch from these draft inputs.

## State
No benchmark launched and no performance data collected. Current registry
entries contain all three native constructors and ICV1/EC1 representations;
preparation-20261209/registered-curves.json retains the readback. Historical
plans remain unchanged. The November ECBench binary/cache is absent from this
fresh workspace; the previous build and plan receipts remain in Git.

Branch codex/rootfinder-v2-launch-20261209 adds shared Rust v2 structural
validation to the MCP adapter and new task images. Fifteen Rust tests, strict
Clippy, formatting, static musl build, original-spec CLI checks, shell/YAML and
existing MCP/remote contracts pass. Source/image/diagnostic-launch, owner,
L2, A/A and replay admission remain separate. Review and deployment are still
required. See preparation-20261209/receipt.json and retained failed/pass logs.

Repository automation merged tracking-only PR #7492 before the source changes;
its merge 9ae03625819ca507d76d3b1b7f5057814db1bd0d contains no implementation.
The tested implementation was published in PR #7497 at source/test commit
ab99fd466eca458bdcab8d4c207b0059e45aacc7. That PR merged at 06:33:23Z as
a78f9464fb28b4a3e2ca8404b1608f4f5ee292d5, despite the draft request and retained
do-not-merge label. Its final head f2f0c725e5a78c3adc7ecf834dcd6bc5e9159b3e
merged main without changing the tested launcher or original study evidence.
No review or review thread was recorded. Required gate, size and artifacts
completed after merge, so CI-green-at-merge is not asserted. The remaining
contracts failure is the unchanged GHS source-closure mismatch on the base;
all 15 launcher tests passed in that job. See followup-20261209/merge-7497.json.
The old PR monitor is disabled. The measurement requirement remains open;
source publication and a PR merge do not satisfy execution admission.

Closure/status PR #7514 also merged, as
94b2e6e788b02e5ae24b798e7010e47c4467a3dd at 07:34:06Z, with final head
a59f9c75fff491220c7c4138acd118f42e06433c. The three required checks passed
after merge. Its monitor is disabled under the explicit stop rule. No new
PR or monitoring chain is opened merely to close this metadata PR. Final
closure records are on codex/rootfinder-7514-closure-20261209 for the next
substantive PR; see followup-20261209/merge-7514.json. The previous records,
specs and source are unchanged. The full measurement remains unexecuted.

Existing trusted-main budget run 48186947051 (December 8) again reports AWS
OIDC denial. No new credential probe was dispatched. This environment has no
bound AWS/checkpoint identity, and the canonical protocol skill remains vault
ciphertext. An existing authenticated route is still required.

## Next steps
Review/deploy the native launch compatibility change. Obtain the existing
authenticated route and canonical protocol access, then read live budget,
reserved/charged lane spend and capacity. Select/publish the exact next source,
build and plan that native instrument with the existing registrations, freeze
the canonical protocol and record a prospective deadline amendment before data.
Pass the S3 checkpoint with hash readback, build/publish the admitted image,
execute the unchanged panel once, and retain full native replay and reports.
Do not infer execution authority from a metadata merge or expired deadline.

## Runs in flight
No experiment or cloud build. Local helper checks completed. The static gate
is taskq/deploy/eks-karpenter/mcp/target/x86_64-unknown-linux-musl/release/isolab-ecbench-spec-gate;
its hash is in the continuation receipt. It only checks metadata and cannot
run a solver or submit a job.

## Stop and success conditions
Success needs admitted cold measurements, full scalar verification/replay,
A/A-qualified timing and complete cost/memory evidence. No launch with failed
checkpoint/admission, unknown budget, unfrozen protocol or expired deadline.
Preserve USD 10, at most three 4,800-second jobs, concurrency one, zero retries.
The original 2026-11-28T04:00:00Z deadline is expired and has not been reset.
Keep the measurement requirement open while access remains unavailable.
