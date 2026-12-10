# Genus-2 split isogeny classes (toy primes)

Study id `hecdlp_bad_isogeny_class_20261209`. Protocol v1 frozen in
`PROTOCOL.md` before the census. Every number `[pcc:unverified]`.

Authorized academic census of public toy primes only. Not a discrete-log
solver, not a matched-ρ comparison, not a genus-3 P2 evaluation.

## What this is

A Honda–Tate classification: which genus-2 Jacobian *isogeny classes* over
`F_p` split as `E1 × E2` (the structurally bad classes for HECDLP), and
which of those classes contain an explicit even-sextic `(2,2)` witness.

Genus-3 prime-order Jacobians cannot split (O1). The live genus-3 lead is
P2 (evaluate `Φ` on points); this directory does not edit that lane.

## Replay

```
cargo test --release --manifest-path research/hecdlp_bad_isogeny_class_20261209/Cargo.toml
cargo run --release --manifest-path research/hecdlp_bad_isogeny_class_20261209/Cargo.toml -- --out research/hecdlp_bad_isogeny_class_20261209
```

A second run byte-matched `receipts/census.json` in this session.

## Artifacts

- `PROTOCOL.md`, `seeds.json` — frozen before outcomes
- `src/lib.rs` — split test, even-sextic H1, exhaustive/sampled census
- `receipts/census.json` — counts
- `figures/split_classes.svg` — split-rate bars
- `REPORT.md`, `RESULTS.md`, `REPORT.pdf`

## Sources checked (KB)

KB unavailable (`scripts/research-kb` has no executable; no MCP). Fallback:
`research/weak_isogeny_classes_20261013/REPORT.md`,
`problems/smith-kernel-isogeny-class-walk.md` (left open),
`research/g3_affine_isogeny_points_20261202/OBSTRUCTION.md` (O1, P2),
`research/hecdlp_point_splitting_g2_20261204/src/curve.rs` (Newton `(N1,N2)`).
