# Anchor-compressed index calculus at p = 2^31 − 1

Self-contained research artifact for the 48-anchor × 32-stride factor base.

- `anchor64.rs` — full standalone source (this is what to build)
- `RESULTS.md` — construction, stage ledger, receipts, and claim boundary
- `runs/` — raw JSON receipts (anchor and baseline, including QoS-pinned runs)
- `make_anchor64.py` — provenance: the delta from the `mt`-lane charged
  1,024-target runner (`research/prime31_bitmap_20261123/corpus.rs`, which is
  not on `main`). The generated `anchor64.rs` is self-contained; the generator
  is included for audit, not as a build dependency.

## Build and run

```sh
rustc --edition 2021 -O anchor64.rs -o anchor64
taskpolicy -t 0 ./anchor64 \
  --p 2147483647 --anchors 48 --strides 32 --targets 1024 --seed 20261123
```

Expected gates on success: `rank 49/49`, `anchor_logs 48/48`,
`base_logs 1536/1536`, `targets_ok 1024`, `rho_mismatch 0`, and
`charged_total_ms` around 110–125 ms on a quiet-enough host.

## Claim boundary

Public synthetic known-answer fixtures only; no key recovery. Constant-factor
only: the pair table and the 1,024-target descent remain rho-class, so no
subexponential claim is made. The 111.191 ms receipt is QoS-pinned on a shared,
heavily loaded host and is **not yet ledger-grade**; an independent
quiet/isolated-host replay and claim-check are required before a ledger row.
