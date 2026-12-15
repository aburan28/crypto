# `F_p` 3-torsion on no-`Δ=0` split genus-2 classes (toy primes)

Study id `hecdlp_odd_degree_20261210`. Protocol v1 frozen in
`PROTOCOL.md` before the run. Every number `[pcc:unverified]`.

Follow-up to `research/hecdlp_fp6_2torsion_20261210/` (PR #7641).
Authorized academic census on public toy primes only. Not a discrete-log
solver, not a matched-ρ comparison, not a genus-3 P2 evaluation.

## What this is

PR #7641 found no Galois-stable `(2,2)` kernel over `F_{p^6}`. Honda–Tate
still names the classes as split. This crate enumerates reduced Mumford
divisors, counts `Jac[3](F_p)`, and compares it to `E1[3]×E2[3]` on the
Honda–Tate traces.

H-3eq and H-rank2 are false: lex-first hits `10/12, 15/20, 25/30, 33/42`
for H-3eq and `0/12, 0/20, 1/30, 2/42` for rank ≥ 2. Almost no
`F_p`-rational `(3,3)` kernel on these models.

## Replay

```
cargo test --release --manifest-path research/hecdlp_odd_degree_20261210/Cargo.toml
cargo run --release --manifest-path research/hecdlp_odd_degree_20261210/Cargo.toml -- --out research/hecdlp_odd_degree_20261210
```

Receipt `receipts/odd.json`
(`f372547d4741f2c417653ca82f9649ec00b7fc2d8b781da16256e43253d28e26`).

## Artifacts

- `PROTOCOL.md`, `seeds.json` — frozen before outcomes
- `src/lib.rs` — Cantor, reduced-divisor enumeration, elliptic 3-torsion
- `receipts/odd.json` — counts
- `figures/odd_hits.svg` — hit/miss bars
- `REPORT.md`, `RESULTS.md`, `REPORT.pdf`

## Sources checked (KB)

KB unavailable (`scripts/research-kb`: no executable; no MCP).
Fallback: fp6 `RESULTS.md` (PR #7641), L06 odd-`ℓ` census,
`hecdlp_pure_ic_r3_g2_20261209/src/curve.rs`,
`problems/smith-kernel-isogeny-class-walk.md` (left open).
