# Resume: Prime31 S5 special-resultant Git custody

## Goal

Execute and independently replay the frozen deterministic Rust diagnostic for
the actual target-specialized S5 polar. Determine whether the second binomial
elimination has full scalar Hankel-generator width `8M^2` at every frozen
depth, or exposes a verified deficient sequence with adjacent growth below
four.

## Lead / hypothesis

The parent study measured the complete cleared Laurent box `[-8,8]^4` and
split rank 15 for both public targets. The lead is that the rank-15 channel may
survive two special binomial eliminations as a scalar recurrence whose width
grows with base below four. Full second-stage Hankel rank for both targets at
all depths is the discriminating negative for this representation.

## Spec

The frozen protocol is `PROTOCOL.md`; the non-S3 custody override is
`GIT_CUSTODY_AMENDMENT_20261202.md`; source closure is recorded by
`SOURCE_MANIFEST.json`, `SOURCE_SHA256SUMS`, and
`GIT_CUSTODY_RECEIPT_20261202.json`. The public targets are `x(G)=1391443431`
and `x([17]G)=1960828035` on
`y^2=x^3+2147483644*x+21` over `p=2147483647`.

## State

The Rust candidate, separately implemented verifier, analyzer, bounded local
wrapper, and byte-replay wrapper are committed. Nine unit tests, formatting,
clippy with warnings denied, offline release compilation, and source-hash
verification passed before the custody amendment. No public-target process has
run and no evidence directory exists. S3 is unavailable; the owner directed
this narrow Git-only continuation. Evidence under it is unregistered and
explicitly not S3-admitted.

## Next steps

1. Complete and push the custody amendment, gate, receipt, and opt-in wrapper.
2. In a fresh clean checkout at the published branch head, run the negative
   custody controls and require a positive preflight receipt.
3. Execute exactly once with:
   `PPLUS_S5_CUSTODY=git_only_owner_override_20261202 PPLUS_S5_TIME_BINARY=/dev/shm/pplus-gnu-time-1.9/bin/time PPLUS_S5_TARGET_DIR=/dev/shm/pplus-s5-special-resultant-release research/pplus_s5_special_resultant_20261202/run_local.sh research/pplus_s5_special_resultant_20261202/evidence-local`.
4. Inspect every status, resource, hash, analysis, and replay file. Commit and
   push the retained evidence before any later scientific action.

## Runs in flight

None.

## Stop and success conditions

Any missing or wrong custody mode, dirty or detached worktree, unpublished
head, hash mismatch, toolchain mismatch, nonzero process exit, cap, transcript
mismatch, analyzer mismatch, or replay difference stops the panel and retains
partial evidence when any exists. `SECOND_GENERATOR_BASE4_STOP` requires full
second-stage rank and exact dimension ratio four for both targets at all
depths. `SPECIAL_RESULTANT_GENERATOR_LEAD` requires a deficient verified rank
sequence with strict adjacent growth below four. Neither outcome alone is an
algorithm pass.
