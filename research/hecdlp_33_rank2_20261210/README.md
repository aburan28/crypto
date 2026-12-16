# Weil isotropy of `Jac[3](F_p)` on rank-2 split models (toy primes)

Study id `hecdlp_33_rank2_20261210`. Protocol v1 frozen in
`PROTOCOL.md` before the run. Every number `[pcc:unverified]`.

Follow-up to `research/hecdlp_odd_degree_20261210/` (PR #7645).
Authorized academic census on public toy primes only. Not a discrete-log
solver, not a matched-ρ comparison, not a genus-3 P2 evaluation, not a
Cosset–Robert image.

## What this is

PR #7645 found `F_3`-rank of `Jac[3](F_p)` equal to 2 on three lex-first
no-`Δ=0` split odd quintics. Rank 2 is necessary for an `F_p`-rational
`(3,3)` kernel and is not sufficient: the Weil pairing `e_3` may be
symplectic. This crate computes Miller/Tate/Weil on `Jac[3](F_p)` and
records isotropy.

H-iso is false on the lex-first panel: `p=13` `(-1,14)` and `(5,26)` are
symplectic. `p=11` `(-3,4)` is isotropic by Galois (`3 ∤ 10`). H-gal,
H-neg, H-pos, and H-enum hold. H-AA is false at `p=11`.

## Replay

```
cargo test --release --manifest-path research/hecdlp_33_rank2_20261210/Cargo.toml
cargo run --release --manifest-path research/hecdlp_33_rank2_20261210/Cargo.toml -- --out research/hecdlp_33_rank2_20261210
```

Receipt `receipts/iso.json`
(`e52933cb0d2097b228138a6f11f3d55b4bf17c0717600953b12b2cc1451bf22e`).

## Artifacts

- `PROTOCOL.md`, `seeds.json` — frozen before outcomes
- `src/lib.rs` — unreduced Cantor composition, Sylvester resultant, Miller/Tate/Weil
- `receipts/iso.json` — counts
- `figures/iso_hits.svg` — target / rank-2 / isotropic bars
- `REPORT.md`, `RESULTS.md`, `REPORT.pdf`

## Sources checked (KB)

KB unavailable (`scripts/research-kb`: no executable; no MCP).
Fallback: odd-degree `RESULTS.md` (PR #7645), Cosset–Robert / Smith
`(3,3)` notes in `problems/smith-kernel-isogeny-class-walk.md` (left
open), L06 odd-`ℓ` census.
