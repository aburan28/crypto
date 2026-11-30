# Prime31 pair-incremental development run

Run only after the exact runner/verifier source is committed and pushed. The
script rejects a source commit that differs from either local `HEAD` or the
tracked upstream branch. It invokes the repository checkpoint gate with the
user-authorized Git-only/no-S3 reason and records the expected no-upload failure
without blocking pushed Git custody. It then builds the pinned native binaries,
sets an 8-GiB address-space limit, and executes the four preregistered native
arms.

```bash
commit=$(git rev-parse HEAD)
research/prime31_shared_coefficient_membership_20261118/run-kummer-pair-incremental-dev-v1.sh 2 "$commit"
```

Advance one rung at a time only after the previous rung's reports and decision
are committed. Do not invoke this script for B12/B16/B31; the binary rejects
held-out sizes. Every query receives the frozen 180-second and 100-million-
conflict request. A planted unknown stops that arm. The separate verifier uses
its own field/group implementation and, at B2, exhausts all 65,536 index/sign
assignments before accepting terminal statuses.

Expected Git-only outputs are under
`results/kummer-pair-incremental-git-only-20261130/b<B>/`. Preserve unknown,
failure, and time records unchanged.
