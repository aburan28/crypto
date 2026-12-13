# H126 credential-free GitHub custody amendment

Filed before any H126 full-panel producer execution. `[pcc:unverified]`

## Cause and custody boundary

Actions run `49154824138` stopped at an incorrect local OIDC-subject
assertion. The corrected run `49156706180` accepted the signed subject and
numeric repository claims, but the owner-controlled AWS role denied
`sts:AssumeRoleWithWebIdentity`. Both runs stopped before checkpointing,
budget or pool admission, image publication, EKS submission, worker creation,
producer execution, verifier execution, mutation execution, or any panel
observation. Their retained receipts record zero scientific attempts.

## Amendment

The full deterministic computation is small enough for a GitHub-hosted
runner. Replace only the blocked AWS/EKS transport with a credential-free
GitHub Actions custody workflow. It must:

1. Check out the exact frozen scientific source revision
   `51e5cdf742fd88cd1586bc17f959414864bc8e25` and verify the SHA-256 values
   in `GITHUB_CUSTODY_LAUNCH.json`.
2. Build static Rust 1.100.0 producer, independent verifier and mutator
   binaries; run self-tests; retain the exact build and source manifest.
3. Assert that no AWS credential environment is present.
4. Execute the producer twice, independently verify both outputs, require
   byte-identical `phases.tsv`, `costs.tsv` and `summary.json`, and require all
   five frozen mutations to be rejected.
5. Retain the complete first result, then use a separate replay job to run a
   third producer, a third independent verification and the same mutation
   refusals from the retained result.

The first credential-free `workflow_dispatch` after this amendment merges is
the only admitted GitHub-hosted scientific execution. It is never rerun; an
ambiguous outcome is reconciled by the same run identity.

## Invariants preserved

The producer, independent verifier, mutator, H125 input, derivation protocol,
seed manifest, eight markers, normalization, two scale controls, admission
threshold, semantic costs and no-label rule are byte-for-byte unchanged.
There is no replacement fit, threshold change, new curve, new marker, timing
claim, ECDLP decoder claim, speed claim or PCC claim.
