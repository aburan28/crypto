# Cosset–Robert `(3,3)` over `F_{p^6}` (toy primes)

Study id `hecdlp_cosset_fp6_20261210`. Protocol v1 frozen in
`PROTOCOL.md` before the run. Every number `[pcc:unverified]`.

Follow-up to `research/hecdlp_cosset_33_20261210/` (PR #7649) and
`research/hecdlp_jac5_fp4_20261210/` (PR #7657). Authorized academic
census on public toy primes only. Not a discrete-log solver, not a
matched-ρ comparison, not a genus-3 P2 evaluation.

## What this is

The `F_p` Cosset gate is closed (`#Jac[2](F_p)=2`). This crate builds
the type `2+3` extension `K=F_{p^2}[α]/(g)` and counts Richelot
splittings over `F_{p^6}`. Fifteen splittings mean the level-2 theta
structure exists over the 2-torsion field. The order-9 isotropic
kernel is already `F_p`-rational (Galois-stable). Odd `(ℓ,ℓ)` formulae
are unimplemented, so H-img was not attempted.

H-enum, H-pos, H-neg, H-formula, H-theta2, H-kernel, and H-gal hold.

## Replay

```
cargo test --release --manifest-path research/hecdlp_cosset_fp6_20261210/Cargo.toml
cargo run --release --manifest-path research/hecdlp_cosset_fp6_20261210/Cargo.toml -- --out research/hecdlp_cosset_fp6_20261210
```

Receipt `receipts/cosset_fp6.json`
(`409e16db082651d11fe4cc8298b918769ecf9f132427dec1f596ab8a1b6225d1`).

## Artifacts

- `PROTOCOL.md`, `seeds.json` — frozen before outcomes
- `src/lib.rs` — `F_{p^6}` splitting count, theta2 gate
- `receipts/cosset_fp6.json` — counts
- `figures/cosset_fp6.svg` — `n_split` versus 15
- `REPORT.md`, `RESULTS.md`, `REPORT.pdf`

## Sources checked (KB)

KB unavailable (`scripts/research-kb`: no executable; no MCP).
Fallback: PR #7649, PR #7651, PR #7641, `isogeny_algos/docs/SURVEY.md`.
