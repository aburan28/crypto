# Dickson-basis S5 Git-only custody amendment

Frozen before the v2 producer executes. The owner has repeatedly stated
“We don’t have S3 rn” and requested a local run. The merged precedent at
`research/pplus_s5_special_resultant_20261202/GIT_CUSTODY_AMENDMENT_20261202.md`
defines the narrow opt-in literal
`PPLUS_S5_CUSTODY=git_only_owner_override_20261202`.

Evidence produced under this literal is labelled
`registered=false`, `checkpoint_s3_admitted=false`, `seed_manifest=null`, and
`proof_model=public_replay`. It is Git-custody evidence, not an S3-admitted run
and not a zero-knowledge proof.

Before the first producer process, `git_custody_gate_dickson.sh` requires a
clean attached worktree, the exact published branch head, a complete tracked
resume record, hashes of every protocol/source/custody file, pinned compiler
versions, and hashes of both release binaries. The successful JSON preflight is
copied into the evidence directory.

The wrapper executes one deterministic candidate, verifier and corruption
panel. On completion or failure, the outputs are committed and pushed before
another scientific action. Git is the only crash-recovery channel while S3 is
unavailable; this limitation remains explicit.
