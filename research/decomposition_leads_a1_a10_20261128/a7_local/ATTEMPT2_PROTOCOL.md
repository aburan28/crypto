# A7 c=5 certificate replay — attempt 2 protocol

Frozen: 2026-11-29 before execution. All outcomes are
`[pcc:unverified]`. This protocol authorizes exactly one fresh certificate
replay and no automatic retry.

## Frozen inputs

- Crypto source revision: `802c836fc155d6a970ee69027c978681438e4209`.
- Workspace source revision: `824c2f28d2764e3fd65e1d2e5265e0d6f4ed4fa2`.
- Independent `chaincheck.c` SHA-256:
  `5ec14e5016fa471143255d38acfa749cc01de25b78fdfe978749c35ebd918a76`.
- Closure certificate SHA-256:
  `c5746830cf82ac1c38ffa7a8416bead7cbb684d20f0be6be832e90c97c6fca7f`.
- Character-design source SHA-256 (gated follow-up only):
  `13dabdd80679e794a159b8fbbdd3f3f896a6fd4f85b04f29a12bb3e90ac12be8`.
- Character-design lock SHA-256 (gated follow-up only):
  `a4ee69e358a26e81a52bce53c40c59b30907a14b03f6c1f4e67ef9d8cc341045`.

The host exposes five logical CPUs and about 17.6 GiB physical RAM with no
swap. Attempt 1 used one OpenMP thread and reached the 1,200-second wall at
3.0048 GiB peak RSS. Attempt 2 uses four OpenMP threads so the checker's final
lower-closure sweep can use four workers while leaving one CPU for the
watchdog and host. Certificate-step replay remains serial.

## Build

Build the checker once from the hash-pinned tracked source:

```bash
git show HEAD:research/chain_sd_bounds_20261115/native/checker/chaincheck.c |
  cc -O2 -fopenmp -x c - \
    -o research/decomposition_leads_a1_a10_20261128/a7_local/chaincheck
```

Record the resulting native binary SHA-256 before execution.

## Exact replay command

Run once from `/workspace/crypto`:

```bash
python3 /workspace/workspace-repo/tools/lead_sweep.py watch \
  --mem-gib 14 --wall 3600 \
  --log research/decomposition_leads_a1_a10_20261128/a7_local/c5-chaincheck-attempt2.log -- \
  env OMP_NUM_THREADS=4 \
  research/decomposition_leads_a1_a10_20261128/a7_local/chaincheck \
  research/chain_sd_bounds_20261115/certs/family_p65537_n3_k10_D5.cert
```

Retain the watcher's stdout as
`a7_local/c5-chaincheck-attempt2-watchdog.json`. Do not retry this command.

## Classification and gate

PASS requires all of:

1. the watchdog returns `status=ok`, `exit_code=0`, and no resource kill;
2. the child log contains exactly one complete JSON result;
3. that result has `verified=true`, `p=65537`, `k=10`, `D=5`,
   `columns=21700`, `rank=18569`, `rank_claimed=18569`, `one_in_V=0`,
   `one_claimed=0`, `closure_sweep=done`, and `sweep_bad=0`; and
4. the input and checker hashes still match this protocol.

A memory or wall kill is `INCOMPLETE`. A non-resource crash, malformed output,
hash mismatch, or completed `verified=false` is `INVALID` for the gated rank
run. Exact joint d=4 must not start unless this gate passes.

## Conditionally admitted exact joint d=4

Only after PASS, freeze a separate protocol and run one complete-mode cell
with `CHARDESIGN_DMIN=4` and `CHARDESIGN_EXACT_LIMIT=20686`, under its own
14-GiB process-tree ceiling, wall no greater than 3,600 seconds, and no retry.
No `subset_core_plus_shell` result counts. A finished producer rank still
remains `[pcc:unverified]` because the current probe emits no independent
character-design witness.
