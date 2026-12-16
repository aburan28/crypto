# H127 H126 fresh-panel custody: run 49493453989

The sole H127 workflow stopped before scientific execution. The frozen panel,
observable, controls, admission rule, and source revision remain unchanged; no
replacement was run or fit. `[pcc:unverified]`

## Fixed identities

- Source PR: [`#8331`](https://github.com/isogeny-labs/crypto/pull/8331), exact
  head `0c7286fa5f66c1faafe114c3eaf2860b4dbb6311`.
- Source PCC run:
  [`49465227544`](https://github.com/isogeny-labs/crypto/actions/runs/49465227544),
  conclusion `success`.
- Source merge commit:
  `7c1f8e43ef91d4eedc271b8fd7d8db48cde00a10`, merged at
  `2026-12-15T07:50:17Z`.
- Sole result workflow:
  [`49493453989`](https://github.com/isogeny-labs/crypto/actions/runs/49493453989),
  attempt 1, dispatched on `main` with
  `source_revision=0c7286fa5f66c1faafe114c3eaf2860b4dbb6311`.
- Protocol: `H127-H126-NORMALIZATION-FRESH-PANEL-001`.
- Frozen panel SHA-256:
  `01ecd8251a8c1b21697e449f7fb40cf2d0da51dc4556bcde6b089a0acc0ccf7e`.

The source PR's protected validation, large-file, artifacts, H127 build, and
PCC gates passed at the exact head. The exact source head is an ancestor of the
merge commit; no H127 scientific path changed in the merge. `[pcc:unverified]`

## Every job and retained artifact

| Job | ID | Outcome | Scope reached |
| --- | ---: | --- | --- |
| `build` | `152365507817` | success | source identity, reviewed tooling, exact source checkout, Rust 1.100.0, contracts, static binaries, retained build archive |
| `experiment` | `152365907402` | failure | reviewed launch tooling, exact source checkout, exact build download, tooling parity, and OIDC claims receipt only |

The experiment failed in `Obtain temporary AWS credentials`. GitHub issued the
expected main-only subject
`repo:isogeny-labs/crypto:ref:refs/heads/main`, but AWS rejected role
`arn:aws:iam::104186811093:role/isolab-remote-launcher-GitHubRole-FaCZneVBkF6D`
with `Not authorized to perform sts:AssumeRoleWithWebIdentity` after the
credential action's retries. `[pcc:unverified]`

| Artifact | ID | Size | ZIP SHA-256 | Custody |
| --- | ---: | ---: | --- | --- |
| `h127-panel-build-49493453989-1` | `16857475166` | 18,925,306 bytes | `6bec0a89d3b7195fedf1fcbef3b7b98086a6b5d79a250170add5c78a21a21c1a` | downloaded; ZIP valid; all 22 internal manifest entries pass |
| `h127-panel-evidence-49493453989-1` | `16856616807` | 845 bytes | `bd7191ea8f286ba097e495934320bab58f8f5afa2117eb74a0c337d3f964d2dd` | downloaded; ZIP valid; contains only `oidc-claims.json` |

Both downloaded ZIP digests equal the GitHub Actions artifact metadata. The
build records `scientific_run_executed=false`; all 17 source-manifest entries
pass, and its regenerated selector output is byte-identical to the frozen
panel. The producer and verifier receipts in that archive are explicitly
historical-fixture-only self-tests, not H127 observations. `[pcc:unverified]`

## Scientific disposition

AWS failed before source checkpoint publication, budget/pool admission, image
publication, the Kubernetes command, any worker, or any frozen-panel program.
The unconditional poll, collect, and upload cleanup steps succeeded as no-ops;
they did not create a scientific payload. `[pcc:unverified]`

| Frozen requirement | H127 outcome |
| --- | --- |
| normalized eight-marker candidate | not evaluated |
| `u=2` scale control | not evaluated |
| `u=3` scale control | not evaluated |
| raw-class ablation | not evaluated |
| target-negation control | not evaluated |
| branch/pole control | not evaluated |
| independent verifier | not executed |
| byte-identical scientific replay | not executed |
| phase mutation | not executed |
| special-symbol mutation | not executed |
| coordinate mutation | not executed |
| curve-identity mutation | not executed |
| cost mutation | not executed |
| panel-identity mutation | not executed |
| semantic operation counters | not produced |
| per-curve admission outcomes | not produced for any of five curves |

Exact execution counts are: zero producer executions, zero verifier
executions, zero scientific replays, zero mutations executed, zero controls
evaluated, and zero per-curve outcomes. These are execution counts, not
invented zero-valued scientific counters. There is no H127 candidate verdict
and no evidence for or against the H126 structural candidate. No scalar label,
decoder, ECDLP solve, speed, or runtime-complexity conclusion is present.
`[pcc:unverified]`

## Imported files

- `custody.json`: exact run, job, artifact, failure-stage, and zero-execution
  record.
- `oidc-claims.json`: the sole retained evidence receipt.
- `build-info.json`: build identity and static binary digests.
- `bundle.sha256` and `source.sha256`: retained internal manifests.
- `SHA256SUMS`: hashes of the compact imported files except itself.

The complete build ZIP remains attached to the workflow under artifact ID
`16857475166`; it is not duplicated in Git. Preserve run `49493453989` as the
single H127 workflow attempt and do not rerun or refit it. A future scientific
evaluation requires a separately preregistered successor identity.
