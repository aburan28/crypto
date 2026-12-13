# H123 custody run 49108544891

Status: `BLOCKED_PRE_EXECUTION`. Run `49108544891` produced no H123
scientific observation and no candidate or control statistic. The frozen
producer executed zero times. No replacement was fit. [pcc:unverified]

## Exact execution boundary

The `contracts` and `build` jobs succeeded. The experiment job checked out
source revision `5df9f72e0e68a9ba2154d585c4ef7fa09b1e7d15`, downloaded the build
artifact, checked mode exclusivity, and then failed at `Obtain temporary AWS
credentials`:

```text
Could not assume role with OIDC: Not authorized to perform
sts:AssumeRoleWithWebIdentity
```

Every scientific step after that boundary was skipped: exact-source
checkpoint, live budget and pool admission, image publication, request
preparation, EKS launch, result download, independent replay, and mutation
refusals. No AWS credential was issued, no image was published, and no EKS Job
or producer process was started.

| Boundary | Observed state |
| --- | --- |
| Contracts | Passed |
| Frozen H123 build | Passed |
| Build-artifact transport into experiment job | Passed |
| AWS OIDC role assumption | Denied |
| Checkpoint and live admission | Not reached |
| Image and EKS Job | Not created |
| Candidate and frozen controls | Not observed |
| Producer / verifier / mutation executions | `0 / 0 / 0` |

The experiment receipt uploader found no files, as expected at this boundary.
GitHub therefore retained one artifact, the credential-free build artifact,
and no result artifact.

## Retained build artifact

Artifact `16674585778`, `isolab-build-49108544891-1`, is 14,224,487 bytes and
has GitHub and independently downloaded archive digest
`1f404a507d6cde8946405052e30528f0473443a11ba03a1c9c5bfae737b0dc6d`.
It expires on 2026-12-20. Its 17 archive entries comprise `SHA256SUMS` plus 16
declared files.

All 16 internal manifest entries pass SHA-256 verification. The internal
source manifest is byte-identical to the manifest at the merged source
revision and has SHA-256
`ce5e42854d277e979a982f7cf5fbd2b766eb502e1c05763a3e92485223484bb0`.
The panel and seed bindings remain:

```text
panel  51dbd0f92a2535f124339cf46cbea69f3cad7bab92d44d9ffdc84bdcbb4bcffc
seeds  9c2669533f190a8306cc3d20ca043053980e8e26c4c7cf2b55ecd64bf2773be8
```

The static MUSL binaries match the internal manifest:

```text
producer c195f437112d68c2a84af015130c0a5ad5a34baafa1f3478041f5291e4b32b76
verifier 28a854064c9e17eb0c2dd904557e6992030fc555b75429be6473ac22bf825c77
mutator  bf13e5728122817a6a2bb8021ea1157dc922a917d77abdd16fe031ee220b168f
```

The three retained self-test receipts say `PASS`, and a custody-only rerun of
each binary's `--self-test` also passed. These checks validate the build; they
do not execute the frozen panel. `build-info.json` explicitly records
`scientific_run_executed: false`.

## Recovery boundary

The repository trust template restricts the role to an exact OIDC subject and
the `sts.amazonaws.com` audience. The deployed role trust is owner-controlled
and cannot be read or changed by this failed identity. Before any successor
dispatch, an authorized AWS operator must read back the role trust, align it
with the exact current `main`-branch GitHub OIDC subject and audience, and
retain that readback. Run `49108544891` must not be rerun automatically.

After an operator-confirmed trust repair, a distinct result PR and distinct zero-retry
workflow run may use the unchanged frozen source. Until then H123 has no
scientific verdict and establishes no scalar recovery, ECDLP algorithm,
subexponential runtime, or speed improvement. [pcc:unverified]

Machine-readable custody evidence is in
`CUSTODY_BLOCKED_49108544891.json`.
