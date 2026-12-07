# Prime31 S5 special-resultant Git-only custody amendment

Frozen before any public-target process in this continuation. The owner's
instruction is: **“We don’t have s3 rn.”** This is a narrow custody override
for the already frozen local diagnostic. It changes neither the mathematical
question nor the stopping rule.

## Evidence class

The opt-in literal is
`PPLUS_S5_CUSTODY=git_only_owner_override_20261202`. Evidence produced under
that literal is labelled:

- `custody_mode="git_only_owner_override_20261202"`;
- `registered=false`; and
- `checkpoint_s3_admitted=false`.

Such evidence is public Git-custody evidence, not an S3-admitted registered
run. It must not be pooled silently with a registered campaign. The default
runner path remains `scripts/checkpoint.sh gate`.

## Unchanged experiment contract

The curve, public targets, S5 polar, depths `M in {2,4,8}`, candidate and
independent verifier algorithms, analyzer decision rule, fresh-process order,
one-thread restriction, 1 GiB virtual-memory cap, 20-minute process cap,
32 MiB stdout cap, deterministic byte replay, and all stop conditions remain
those of `PROTOCOL.md` and `SOURCE_MANIFEST.json`.

There is still no seed: `seed_manifest=null`. The proof model remains public
deterministic replay, not zero knowledge. No pair tensor, pair grid, FFT, S3
oracle, or cross-target amortization is introduced. This amendment authorizes
one execution of the complete frozen panel, not adaptive reruns.

## Git custody gate

Before the first target process, `git_custody_gate.sh` requires:

1. the exact opt-in literal above;
2. a clean attached worktree, including no untracked files;
3. the current `HEAD` to equal the freshly fetched remote head of the exact
   continuation branch;
4. the tracked resume record to contain every required section and no
   placeholder;
5. exact hashes for the protocol, source, manifest, runner, verifier, custody
   amendment, resume record, gate, Rust release binaries, and GNU Time; and
6. the frozen compiler and Cargo versions.

The wrapper builds into memory-backed storage before admission, but invokes no
candidate, verifier, or analyzer until the gate returns a complete JSON
receipt. The successful receipt is copied into the evidence directory and its
hash is recorded in `RUN.txt`.

The run occurs in an isolated clean checkout. The pre-existing user-owned
untracked research directory in the original worktree is neither uploaded nor
ignored by the gate.

## Result custody

The wrapper is one indivisible panel. On completion, failure, or cap, retain
the generated evidence exactly, commit it, and push it before any follow-up
scientific action. Each uncompressed transcript is capped at 32 MiB and then
deterministically gzip-compressed, so no result file may approach GitHub's
100 MiB per-file limit. A push failure blocks all continuation.

Git publication is the only crash-recovery mechanism while S3 is unavailable.
That limitation remains explicit. All resulting statements remain
`[pcc:unverified]` unless a later signed verifier grants standing.
