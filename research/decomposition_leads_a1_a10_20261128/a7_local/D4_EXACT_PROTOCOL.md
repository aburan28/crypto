# A7 c=5 exact joint d=4 protocol

Frozen: 2026-11-29 after the c=5 certificate gate passed and before the rank
run. All outcomes are `[pcc:unverified]`. This protocol admits exactly one run
and no retry.

## Admission receipt

The prerequisite replay finished with watchdog status `ok`, exit status 0,
wall 866.541 seconds, and peak RSS 3.0054 GiB. Its sole child record has
`verified=true`, `p=65537`, `k=10`, `D=5`, `columns=21700`, `rank=18569`,
`rank_claimed=18569`, `one_in_V=0`, `one_claimed=0`,
`closure_sweep=done`, `sweep_rows=3163`, and `sweep_bad=0`.

- Gate log SHA-256:
  `c3cbf3541fc8d87f5a6df3fdafdf5d6f5455ca995d67d80ac4c98e9dbe64a7b1`.
- Gate watchdog SHA-256:
  `ab4958ea2dbbf999e35e2bed58645d14223abfd3b966c602aa43361a2c910ae0`.

## Frozen producer

- Probe source SHA-256:
  `13dabdd80679e794a159b8fbbdd3f3f896a6fd4f85b04f29a12bb3e90ac12be8`.
- Cargo lock SHA-256:
  `a4ee69e358a26e81a52bce53c40c59b30907a14b03f6c1f4e67ef9d8cc341045`.
- Input certificate SHA-256:
  `c5746830cf82ac1c38ffa7a8416bead7cbb684d20f0be6be832e90c97c6fca7f`.
- Release binary SHA-256:
  `080ca6c16a10183f5c68bf229bf9d72380016ed5eaf95e4c110397e41cb2ac1d`.
- Toolchain: `cargo 1.87.0 (99624be96 2025-05-06)`,
  `rustc 1.87.0 (17067e9ac 2025-05-09)`.

The release binary was built with `--release --locked`, with
`CARGO_TARGET_DIR` under `a7_local`. The crate has no external dependencies.

## Exact command

Run once from `/workspace/crypto`:

```bash
python3 /workspace/workspace-repo/tools/lead_sweep.py watch \
  --mem-gib 14 --wall 3600 \
  --log research/decomposition_leads_a1_a10_20261128/a7_local/joint-d4-exact.log -- \
  env CHARDESIGN_DMIN=4 CHARDESIGN_EXACT_LIMIT=20686 \
  research/decomposition_leads_a1_a10_20261128/a7_local/target/release/lead1-chardesign \
  chardesign-cert \
  research/chain_sd_bounds_20261115/certs/family_p65537_n3_k10_D5.cert \
  18 0 3 4 joint
```

Retain the watcher's stdout as `joint-d4-exact-watchdog.json`. Do not retry.

The environment forces the full 20,686-mode set into the exact branch. A
`subset_core_plus_shell` result is invalid for this protocol.

## Classification

- `FINISHED_SEPARATES`: watchdog `ok`, exit 0, complete producer output with
  `d=4`, `modes=20686`, `method=exact`, and `separates_1=true`.
- `FINISHED_NO_SEPARATOR`: the same conditions with
  `separates_1=false`. This would admit a separately amended d=5 plan; the
  current source's fixed 6-GiB matrix guard blocks exact joint d=5.
- `INCOMPLETE`: watchdog `timeout`, `oom_killed`, `oom_kernel`, or
  `oom_alloc`. Preserve peak RSS and the last progress line; infer no rank.
- `INVALID`: a non-resource crash, source/input/binary hash mismatch, missing
  or malformed terminal record, `BLOCKED`, or any method other than `exact`.

Even a finished result is producer-only `[pcc:unverified]`: this probe emits no
separator vector or row-space certificate for an independent result checker.
