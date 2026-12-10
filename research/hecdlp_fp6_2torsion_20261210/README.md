# Richelot `(2,2)` using 2-torsion over `F_{p^6}` (toy primes)

Study id `hecdlp_fp6_2torsion_20261210`. Protocol v1 frozen in
`PROTOCOL.md` before the run. Every number `[pcc:unverified]`.

Follow-up to `research/hecdlp_fp2_2torsion_20261209/` (PR #7633).
Authorized academic walk on public toy primes only. Not a discrete-log
solver, not a matched-ρ comparison, not a genus-3 P2 evaluation.

## What this is

PR #7633 showed type `2+3` over `F_{p^2}`: no three `F_{p^2}`-rational
`Gi`. This crate adjoins the irreducible cubic remainder,
`K = F_{p^2}[α]/(g)`, and asks whether a quadratic splitting over
`F_{p^6}` exhibits a `Δ = 0` product kernel that is Galois-stable
under `x ↦ x^p`.

H-fp6 and H-gal are false: lex-first hits `0/12, 1/20, 0/30, 0/42`
with **zero** Galois-stable kernels. Extra scan finds `Δ=0` models at
`p=7` (`84`) and `p=13` (`468`), still `0` Galois-stable.

## Replay

```
cargo test --release --manifest-path research/hecdlp_fp6_2torsion_20261210/Cargo.toml
cargo run --release --manifest-path research/hecdlp_fp6_2torsion_20261210/Cargo.toml -- --out research/hecdlp_fp6_2torsion_20261210
```

A second run byte-matched `receipts/fp6.json` in this session
(`49e98fec83e5ca19cf00b2adbd8d4735c53fffc6a0b600d480cd8d295378a2a2`).

## Artifacts

- `PROTOCOL.md`, `seeds.json` — frozen before outcomes
- `src/lib.rs` — `F_{p^6}` arithmetic, Richelot `Δ`, Galois stability
- `receipts/fp6.json` — counts
- `figures/fp6_hits.svg` — hit/miss bars
- `REPORT.md`, `RESULTS.md`, `REPORT.pdf`

## Sources checked (KB)

KB unavailable (`scripts/research-kb`: no executable; no MCP).
Fallback: `F_{p^2}` `RESULTS.md` (PR #7633), glue `RESULTS.md` (PR #7623),
walk `RESULTS.md` (PR #7619), census `RESULTS.md` (PR #7600),
`isogeny_algos/src/genus2.rs` (`richelot`, `split`, `Zp2`),
`problems/smith-kernel-isogeny-class-walk.md` (left open).
