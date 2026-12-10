# Cosset–Robert `(3,3)` gate on isotropic `Jac[3]` models (toy primes)

Study id `hecdlp_cosset_33_20261210`. Protocol v1 frozen in
`PROTOCOL.md` before the run. Every number `[pcc:unverified]`.

Follow-up to `research/hecdlp_33_rank2_20261210/` (PR #7648).
Authorized academic census on public toy primes only. Not a discrete-log
solver, not a matched-ρ comparison, not a genus-3 P2 evaluation.

## What this is

PR #7648 found isotropic `Jac[3](F_p)` of order 9 on three named models.
A Cosset–Robert / Bruin–Flynn–Testa `(3,3)` over `F_p` needs a rational
even-level theta structure, typically `#Jac[2](F_p) = 16`. This crate
counts `Jac[2](F_p)` by Cantor doubling and records the gate.

H-theta2 is false: every isotropic target and both symplectic controls
have `#Jac[2](F_p) = 2`. H-img was not attempted. H-kernel, H-enum,
H-neg, and H-pos hold. Honda–Tate split is not contradicted.

Obstruction: `problems/cosset-robert-theta2-split-quintics.md`.

## Replay

```
cargo test --release --manifest-path research/hecdlp_cosset_33_20261210/Cargo.toml
cargo run --release --manifest-path research/hecdlp_cosset_33_20261210/Cargo.toml -- --out research/hecdlp_cosset_33_20261210
```

Receipt `receipts/cosset.json`
(`36a5429b5515c8b8bf2264ad1f84e72a2b73b3bb117655756f7e9220e431bfd1`).

## Artifacts

- `PROTOCOL.md`, `seeds.json` — frozen before outcomes
- `src/lib.rs` — `jac2_of` via Cantor doubling; gate scan
- `receipts/cosset.json` — counts
- `figures/cosset_gate.svg` — jac3 / jac2 bars per named model
- `REPORT.md`, `RESULTS.md`, `REPORT.pdf`

## Sources checked (KB)

KB unavailable (`scripts/research-kb`: no executable; no MCP).
Fallback: isotropy `RESULTS.md` (PR #7648),
`isogeny_algos/docs/SURVEY.md` (odd `(ℓ,ℓ)` unimplemented),
`problems/smith-kernel-isogeny-class-walk.md` (left open; this is a
different obstruction).
