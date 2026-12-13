# Protocol 019 qualified dispatch: censored before scientific launch

## Result

The one frozen, main-only dispatch of Protocol 019 did not reach the candidate
or either control family. GitHub Actions run
[`48691431464`](https://github.com/isogeny-labs/crypto/actions/runs/48691431464)
built and transported the exact merged source
`f9ddff87a4983d4f0718d29d9a7921b095a34ae7`, then failed closed at the
pre-spend OIDC-subject assertion. The retained token carried the standard
GitHub subject

```text
repo:isogeny-labs/crypto:ref:refs/heads/main
```

while the frozen workflow required

```text
repo:isogeny-labs@347052081/crypto@1221029056:ref:refs/heads/main
```

The result is therefore
`CENSORED_PRESPEND_OIDC_SUBJECT_MISMATCH`: no scientific observation, not a
positive or negative result for kernel incidence.

## What ran

The build job passed in 5 minutes 42 seconds. Independent post-run custody
checked the GitHub artifact ZIP digest, its inner transport checksum, all
55 bundle-manifest entries, all 95 source files against the exact Git objects,
the identical before/after source snapshots, and all 17 refreeze links from
stages 3 through 20. The retained build also reports:

- native producer tests: 3 passed, 0 failed;
- independent verifier tests: 10 passed, 0 failed;
- msolve 0.11.0 tests: 71 passed, 0 failed;
- both warnings-denied Clippy checks passed;
- custody audit: `AUDIT_PASS`;
- `scientific_run_executed:false`.

The experiment job restored that exact tested bundle and verified the launch
tooling byte-for-byte against the selected revision. Its first failure was the
OIDC assertion. AWS credential acquisition, source checkpointing, live budget
and pool admission, benchmark-record creation, image publication, EKS launch,
pod creation, and payload collection were consequently skipped.

## Candidate and controls

| arm family | frozen role | msolve calls | status |
|:--|:--|--:|:--|
| candidate-A / candidate-B | curve-derived kernel-incidence candidate and A/A replay | 0 | `NOT_INVOKED` |
| random-A / random-B | support-matched random control and A/A replay | 0 | `NOT_INVOKED` |
| toy-A / toy-B | exhaustive planted toy control and A/A replay | 0 | `NOT_INVOKED` |

The build-only unit and solver tests are custody controls; they are not
substitutes for any frozen arm. There is no candidate extraction, random
extraction, complete census, deterministic profile, scientific mutation
replay, or timing measurement to compare.

## Artifact custody

| retained object | GitHub ID | bytes | SHA-256 |
|:--|--:|--:|:--|
| exact build closure | `16475894257` | 34,614,719 | `f0f636997ad4c2693643c9b8ec19b171a103b07caa8aed03022177f6f2e8c98c` |
| evidence closure | `16476268831` | 865 | `248521d341d7c6ecce187d8c60ebfdedf9bc5ad2033c74c99313ad3357c8503a` |
| OIDC claim within evidence | — | 677 | `d72a30ede65000ac7028a2136713820c69b5598bf2919bbdc8e455e0176942a0` |

The evidence ZIP contains exactly the OIDC claim document and no scientific
files. `ARTIFACTS.json`, `BUILD_AUDIT.json`, `RESULT.json`, and
`VALIDATION.json` provide the machine-readable custody and
requirement-to-evidence map. The large build artifact remains in GitHub under
the workflow's 30-day retention policy; it is referenced by digest rather
than duplicated in Git.

## Decision and boundary

Protocol 019 permits no rerun and no fitted replacement after the frozen
dispatch. None was issued. The workflow source is therefore preserved as run,
including the malformed expected-subject string. A corrected identity contract
would be a separately frozen successor experiment, not a replacement result
for Protocol 019.

No performance metric is admitted, and no canonical performance graph or
leaderboard changes: there is no graphable scientific observation. The
accompanying explanatory diagram records the gate waterfall instead. Nothing
here supports a speed, subexponential, scalar-recovery, complete-ECDLP, or
candidate-versus-random claim.
