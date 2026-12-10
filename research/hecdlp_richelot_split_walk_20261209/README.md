# Richelot walk inside split genus-2 classes (toy primes)

Study id `hecdlp_richelot_split_walk_20261209`. Protocol v1 frozen in
`PROTOCOL.md` before the walk. Every number `[pcc:unverified]`.

Follow-up to `research/hecdlp_bad_isogeny_class_20261209/` (PR #7600).
Authorized academic walk on public toy primes only. Not a discrete-log
solver, not a matched-ρ comparison, not a genus-3 P2 evaluation.

## What this is

A Honda–Tate class that splits as `E1 × E2` is already bad for HECDLP. The
census found split odd quintics whose `(t,s)` is missing from the even-sextic
box. This crate asks whether an `F_p`-rational Richelot `(2,2)` chain from
those quintics reaches a `Δ = 0` kernel, which exhibits the product.

## Replay

```
cargo test --release --manifest-path research/hecdlp_richelot_split_walk_20261209/Cargo.toml
cargo run --release --manifest-path research/hecdlp_richelot_split_walk_20261209/Cargo.toml -- --out research/hecdlp_richelot_split_walk_20261209
```

A second run byte-matched `receipts/walk.json` in this session.

## Artifacts

- `PROTOCOL.md`, `seeds.json` — frozen before outcomes
- `src/lib.rs` — quadratic splittings, Richelot, BFS, extra `Δ=0` scan
- `receipts/walk.json` — counts
- `figures/walk_hits.svg` — hit/miss bars
- `REPORT.md`, `RESULTS.md`, `REPORT.pdf`

## Sources checked (KB)

KB unavailable (`scripts/research-kb` has no executable; no MCP). Fallback:
census `RESULTS.md` (PR #7600), `isogeny_algos/src/genus2.rs`,
`ecdb/src/import/richelot.rs`,
`problems/smith-kernel-isogeny-class-walk.md` (left open).
