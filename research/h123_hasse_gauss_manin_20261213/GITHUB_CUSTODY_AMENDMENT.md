# H123 credential-free GitHub custody amendment

Custody protocol ID: `H123-HASSE-JETS-GITHUB-CUSTODY-002`

Scientific protocol: `H123-TARGET-TETHERED-HASSE-JETS-001`

Status: frozen before any H123 panel observation. Runs `49104926865`,
`49106343013`, and `49108544891` all stopped before producer execution. The
last run retained the exact build but AWS denied
`sts:AssumeRoleWithWebIdentity` before checkpoint, admission, publication or
launch. Producer, verifier and mutation execution counts remain `0/0/0`.
[pcc:unverified]

## Purpose and unchanged scientific boundary

This protocol amends only H123's execution transport. It supersedes the EKS
Spot sentence in the parent protocol because the deployed GitHub OIDC role
trust is owner-controlled and has repeatedly denied the current repository
identity. It does not change the observable, deformation, panel, population,
labels, seed streams, statistics, nulls, controls, costs, decision rule,
producer, verifier, mutator, Lean theorem or claim boundary.

The immutable scientific source revision is
`5df9f72e0e68a9ba2154d585c4ef7fa09b1e7d15`. Bind these source files exactly:

```text
109022f0019bba423ff2ebf293e06db73788c8e8413c816077b674a303031756  h123_hasse_jets.rs
a08103fbdf20fd87cfd2dff2d96b9c7e56b3a2510becad7aca02b0f05aacef10  h123_hasse_jets_verify.rs
1537f98de8b00891efe0bba06bb8b1cad3d32a68329e377b08f5d60da1bb38df  h123_hasse_jets_mutate.rs
06725e5ab80071fd0d2fcb951957b1b48b41f466f342f558a5d9d003f57dcf4d  PROTOCOL.md
001d49732a59c1b457150d064f0d4d5e00166e4f7499c39af349dd06cef5f37b  REGISTRATION.md
51dbd0f92a2535f124339cf46cbea69f3cad7bab92d44d9ffdc84bdcbb4bcffc  PANEL.json
9c2669533f190a8306cc3d20ca043053980e8e26c4c7cf2b55ecd64bf2773be8  seed-manifest.json
ce5e42854d277e979a982f7cf5fbd2b766eb502e1c05763a3e92485223484bb0  SOURCE_MANIFEST.json
2bafe271f1b2f6e6eb1a100f672f81e2b16bbe30b6db29ac579c0740dfe9eddf  src/hash/sha256.rs
6ce07ffe6037cd36c7118bff63b513a3bf787d6bb5ff6e9eb177e2dcac7b5b2f  h123-hasse-jets/build-bundle
683f6817d529eef41a761ce23b0435ecb4c9bbe6b6950a5e421df5a7e1338d99  h123-hasse-jets/run
```

The frozen panel and seed hashes remain respectively `51dbd0f9...` and
`9c266953...`. The source manifest remains byte-identical to the one inspected
in build artifact `16674585778` from run `49108544891`.

## Credential-free custody

The successor is a manual `workflow_dispatch` workflow on `main`, with only
`contents: read` and `actions: read`. It has no `id-token` permission, AWS
credential action, cloud role, image publication, cluster access, paid worker
or persistent secret. It runs on GitHub-hosted `ubuntu-24.04`. Wall, CPU and
RSS values are transport diagnostics and are not scientific timing or a speed
comparison.

The workflow admits only its earliest indexed dispatch, only attempt 1, and
uses a non-cancelling concurrency group. Any later dispatch or rerun is
refused before build or producer execution. A result job has no retry loop.
The workflow and this amendment must merge before the first dispatch; no
scientific entry point may execute on a pull-request revision.

## Build, execution and verification

1. The contract job checks out the exact immutable source and the merged
   custody files, checks every bound digest, checks that the current run
   is the first dispatch and attempt 1, and retains an admission receipt.
2. The build job installs Rust `1.100.0` with the static MUSL target, invokes
   the frozen `build-bundle` from the immutable source revision, and runs only
   the three already-frozen self-tests. It retains the source, manifest,
   binaries, self-test receipts, amendment, launch manifest and internal
   `SHA256SUMS`. `build-info.json` must still say
   `scientific_run_executed: false`.
3. The result job hash-checks that bundle and invokes the frozen `run` entry
   point exactly once. That entry point performs two byte-identical producer
   executions, two verifier executions, and refuses the seven frozen
   mutations `coordinate`, `jet`, `bit`, `pair`, `control`, `seed`, and
   `cost`. It retains partial evidence and a terminal transport receipt even
   on nonzero exit or timeout; there is no scientific retry.
4. A distinct artifact job downloads both retained artifacts, checks their
   internal manifests and custody bindings, and refuses success unless the
   result receipt records two producer executions, two verifier executions,
   byte-identical output and all seven mutation refusals.

The candidate and every frozen control are reported exactly from the retained
`result.json` and `calibration.tsv`. No replacement statistic, alternate jet,
curve subset, polarity rule or zero rule may be fit.

## Pre-dispatch qualification

Before merge, source qualification may parse the workflow, check all hashes,
compile the exact frozen programs and run only `--self-test` and synthetic
custody fixtures. It must not invoke the producer with the frozen panel and
seeds. The first permissible H123 panel execution under this amendment is the
first admitted `main` dispatch after the amendment and workflow merge.

## Sources checked

The custody design follows the repository's existing credential-free H116
affine-torsor and H115 Frobenius--Kummer workflows, and the H122 two-producer,
two-verifier artifact contract. Those precedents show the transport and
artifact pattern; they do not supply H123 observations. GitHub's pinned
checkout, upload-artifact and download-artifact actions are reused at their
existing repository revisions.

## Claim boundary

This amendment creates no scientific value by itself. A successful dispatch
would be a bounded public-toy component result under the original H123 rule.
It would establish neither scalar recovery, a generic prime-field ECDLP
algorithm, subexponential complexity nor a speed improvement.
[pcc:unverified]
