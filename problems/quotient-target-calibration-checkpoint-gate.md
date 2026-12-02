# Native quotient target calibration cannot launch before its S3 checkpoint

- **Status:** `open`
- **Kind:** configured access; upload authorization is recorded
- **Affected work:** [native target continuation](../research/quotient_calibration_20261025/target-native/README.md); [P-192 stagewise tangent expansion](../research/p192_quartic_stagewise_tangent_20261130/README.md); [Prime31 S5 special-resultant diagnostic](../research/pplus_s5_special_resultant_20261202/PROTOCOL.md)
- **Next action owner:** user for the environment connection; then the repository operator
- **Last updated:** 2026-12-02

## Requirement and observed blocker

The parent protocol's fixed curve, kernel, frame and all 32 coordinate
challenges remain unchanged. Native target arithmetic and the three-phase
calibration/evaluation/reference path are implemented. Fixed component tests
pass, including all three historical target fixtures. The certified-anchor
frame and new challenge targets have not been computed.

AGENTS.md requires a successful remote resume checkpoint before an
experiment starts. The official `scripts/checkpoint.sh gate` exits 1:

> no way to upload: no AWS profile 'ecc-challenges-new', no
> CHECKPOINT_UPLOAD_TOKEN, no /home/agent/.config/checkpoint/upload-token

A proposed temporary raw-key process was then rejected before execution by
automatic approval review. Its stated reason was that the transcript did
not specifically authorize that credential use or the new checkpoint
payload/destination; it instructed against solicitation/reuse or an indirect
bypass. The action was not retried, the helper was removed, and the gate
remains unsatisfied.

The earlier explicit approval covered PR #2569 auto-merge and one exact
67,540-byte raw-log archive upload. That completed publication is preserved;
this record does not reopen it or ask to approve it again.

## Concrete prepared action

Upload standard resume snapshots for branch
`codex/quotient-target-calibration-20261026` through the repository's normal
checkpoint tool to:

`s3://setec-astronomy-artifacts/checkpoints/crypto/codex__quotient-target-calibration-20261026/`

The snapshots contain this branch's code, protocol/specification, resume
note and same-branch run state, plus the standard LATEST pointer. The local
review-only initial preview is 43,171 bytes with SHA-256
`ad0c0f06b1ab8223f5943abba62c73dc5d99e3656cb3da16272c10d80dd4f96e`.
It contains a branch bundle at `caec72812`, the protocol and the resume note;
no credentials, source/image lookup table or other-repository state.
The preview is not a successful S3 checkpoint.

On 2026-10-30 the user explicitly approved the ongoing same-branch uploads
described above. No further approval is needed for that scope. The resumed
environment (configuration revision34) reports current observations with no
secret, runtime-variable or outbound-identity bindings, and the normal gate
again exits1 with the same missing-transport error. The authorization part
is complete; configured access remains open. No raw-key helper was retried.

Current repository instructions route the pending target experiment to EKS
Spot. The draft record retains the same inputs, one-thread/2-GiB/3600-second
bounds and acceptance threshold. Its matching target image and supported
custom-command route still need qualification; the standard GitHub workflow
builds ecbench and does not execute this standalone target binary.

## Exit criteria and next discriminating step

1. Configure a supported AWS connection or checkpoint upload token through
   environment settings; upload authorization is already recorded.
2. Use the normal checkpoint gate and retain its actual successful receipt.
3. Record preflight diagnostics, instrument hashes and the analysis hash;
   freeze and commit the execution record before affected target data.
4. Run the declared nine-point calibration, freeze/checkpoint the matrix,
   and test every fixed challenge without refitting or replacement.

The [preparation report](../research/quotient_calibration_20261025/reports/preparation-20261026T1824Z/REPORT.md)
links the implemented work, fixed checks and proof record. A successful
checkpoint resolves this access blocker; it does not prove a calibration,
inverse transfer, global identity, speed improvement or vulnerability.

## P-192 stagewise tangent continuation, 2026-11-30

The same configured-access condition stopped the frozen P-192 nonlinear
tangent/large-prime run before its first scientific invocation.  The exact
official gate output was again:

> no way to upload: no AWS profile 'ecc-challenges-new', no
> CHECKPOINT_UPLOAD_TOKEN, no /home/agent/.config/checkpoint/upload-token

The protocol, deterministic input manifest, native producer, separate
GMP/OpenSSL checker and exact run command were merged in PR #5812; the control
audit merged in PR #5816, the ledger note merged in PR #5820, and the
post-evidence acceptance gate merged in PR #5823. Capacity and pending result
continuation merged in PR #5830. Static audit found and repaired missing
promised mutation/fixture controls;
both native workers then passed strict `-Werror` compilation.  No source point
has been classified and no relation, yield, rank, closure or performance
outcome had been observed at that point.

PR #5837 then merged the exact main-only transport and the one frozen dispatch,
[run 46354839927](https://github.com/isogeny-labs/crypto/actions/runs/46354839927),
passed contracts and its 47-second static build but failed at the first AWS
credential step with `sts:AssumeRoleWithWebIdentity` denied.  The 134-second
experiment job did not run checkpoint, budget, pool, image, request, EKS,
producer, checker or replay stages.  A separate H116 dispatch using the same
role failed identically, so this is a shared role-trust boundary rather than a
P-192 command failure.  The complete pre-scientific receipt is retained as
unsigned, unverified evidence under the P-192 study directory.
[pcc:unverified]

The repository now uses GitHub's immutable OIDC subject format.  Its observed
prefix is `repo:isogeny-labs@347052081/crypto@1221029056`; the required exact
main subject is
`repo:isogeny-labs@347052081/crypto@1221029056:ref:refs/heads/main`.  An
authorized AWS deployment operator must read back the current trust and run
the existing parameterized `remote/deploy-remote` entrypoint with precisely
that `ISOLAB_GITHUB_SUBJECT`.  No wildcard or laptop credential substitution is
needed.  After trust readback/repair, pass the official gate and run the one
frozen 1,536-source command without schedule changes or retries.  The transport
preserves bounded-negative results and replays the separate checker off-worker.

## Prime31 S5 special-resultant continuation, 2026-12-02

The same configured-access condition stopped the frozen local Prime31 S5
special-resultant panel before its first public-target process. The Rust
candidate, separately implemented verifier, analyzer, bounded launcher, and
byte-replay launcher are committed at `b1e1a17f07`; source manifest commit
`e549970fc3` pins the protocol, source hashes, compiler, public targets, and
depths `M in {2,4,8}`. Formatting, eight unit tests, clippy with warnings denied,
and all frozen source hashes passed. No resultant coefficient, target rank,
determinant, operation count, or resource measurement has been observed.

After a complete `.resume/RESUME.md` passed the local content check,
`scripts/checkpoint.sh gate` stopped with:

> no way to upload: no AWS profile 'ecc-challenges-new', no
> CHECKPOINT_UPLOAD_TOKEN, no /home/agent/.config/checkpoint/upload-token

The selected Cloud environment reported current running/connected state and
unrestricted network policy, but no secret binding or outbound identity that
could supply the checkpoint uploader. The environment-change interface exposes
no existing checkpoint vault secret to bind. No bypass, alternate bucket,
local-only substitute, raw credential, or scientific command was attempted.

The exact next step is to bind a scoped checkpoint upload token (or the
configured AWS profile), rerun the official gate to a successful receipt, and
then execute once:

`research/pplus_s5_special_resultant_20261202/run_local.sh research/pplus_s5_special_resultant_20261202/evidence-local`

That run remains bounded to fresh one-thread/one-target processes, 1 GiB virtual
memory, 20 minutes per process, and byte-for-byte replay. A successful
checkpoint only admits the run; it does not establish a rank outcome,
subquadratic recurrence, algorithm pass, or ECDLP advantage.
