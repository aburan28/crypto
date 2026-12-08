# Git-only custody amendment

Frozen before any public-target process. The owner has repeatedly stated that
S3 storage is unavailable. For this bounded local continuation only, the
required custody mode is
`PPLUS_S5_BLOCK_CUSTODY=git_only_owner_override_20261202`.

The override changes custody, not science. The frozen targets, Dickson depths,
candidate/verifier separation, state/work ledgers, controls, decision rule,
one-thread/1-GiB/20-minute caps, and no-pair-tensor/no-root-grid/no-S3/no-cross-
target conditions in `PROTOCOL.md` are unchanged.

Before the first target process, `git_custody_gate.sh` requires a clean attached
worktree, the exact expected branch, a published remote head, source hashes,
the frozen-source ancestor, exact toolchain and executable hashes, and the
owner literal above. Evidence is written once to a new directory, hashed, and
committed to Git. A missing or mismatched condition fails closed.

The retained replay is public deterministic evidence, not zero knowledge:
`seed_manifest=null`, `zkp=0`, and `[pcc:unverified]`.
