# Prime31 selector-SAT Git-only custody amendment

Frozen 2026-11-29 before any selector grader or solver row in this
continuation. The owner's instruction is: **“Ignore s3 for now.”** This is a
narrow custody override, not a mathematical or performance-protocol change.

## Evidence class

Rows launched with
`PRIME31_SELECTOR_CUSTODY=git_only_owner_override_20261129` are labelled
`custody_mode="git_only_owner_override_20261129"`, `registered=false`, and
`checkpoint_s3_admitted=false`. They are local Git-custody evidence and do not
satisfy the original protocol's S3 checkpoint requirement. Reports must not
call them registered rows or silently pool them with an S3-admitted campaign.
The default launcher path remains `scripts/checkpoint.sh gate`.

## Unchanged experiment contract

The curve, generator, factor-base construction, slot weights, panel seed,
planted and natural targets, exact Boolean circuit, native CNF and XNF solver
sources, semantic-priority mode, independent affine EC replay, forbidden
counters, 900-second and 16-GiB per-case caps, one-thread requirement,
1,000,000,000-conflict budget, B4/B6/B8 rung order, and `B^4` advancement rule
remain exactly those in `PROTOCOL_SELECTOR_SAT_20261120.md` and
`protocol-selector-sat-v1.json`.

The smoke selection rule is frozen before grader data in this continuation:
at each rung use planted index `00` and the lowest natural panel index labelled
negative by the isolated grader. Grader labels and witnesses never enter the
candidate process. Run native CNF semantic priority before native XNF semantic
priority. Stop an arm after two consecutive rung timeouts or one OOM. No
B12/B16/B31 or complete B8 panel is enabled by this amendment.

## Git custody gate

Before every grader or solver row, `git_custody_gate.sh` requires:

1. the exact override literal above;
2. a clean, attached worktree;
3. the current HEAD to equal its published remote branch head or already be an
   ancestor of freshly fetched `origin/main`;
4. exact hashes for the selector candidate, isolated grader, native solver,
   human and machine protocols, amended launchers, this amendment, and the
   Git-custody gate itself.

The launchers embed the complete successful Git-gate JSON object in each row's
summary as `custody_preflight`; it is not only terminal output.

Source, selected inputs, compact summaries, command/resource records, solver
records, replay receipts, and rung decisions are committed and pushed before
the next rung starts. Raw artifacts at most 90 MiB are committed directly.
Larger raw formulas, models, stdout, or stderr are gzip-compressed and split
into deterministic chunks of at most 90 MiB; Git contains every chunk plus a
SHA-256/byte-count/reassembly manifest. `pack_git_artifacts.sh` performs that
conversion and verifies the reconstructed original SHA-256 before removing a
large uncompressed source file. A push failure blocks the next row.

Because no S3 snapshot exists, Git publication is the only crash-recovery and
custody mechanism for these rows. That limitation remains explicit even when
all hashes and mathematical checks pass. All standing is `[pcc:unverified]`.
