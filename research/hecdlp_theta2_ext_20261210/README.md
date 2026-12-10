# 2-torsion field of isotropic `Jac[3]` models (toy primes)

Study id `hecdlp_theta2_ext_20261210`. Protocol v1 frozen in
`PROTOCOL.md` before the run. Every number `[pcc:unverified]`.

Follow-up to `research/hecdlp_cosset_33_20261210/` (PR #7649).
Authorized academic census on public toy primes only. Not a discrete-log
solver, not a matched-ρ comparison, not a genus-3 P2 evaluation.

## What this is

PR #7649 found `#Jac[2](F_p)=2` on the isotropic models, blocking
Cosset–Robert over `F_p`. This crate factors each named odd quintic,
records the 2-torsion field degree `k`, and checks
`#Jac[2](F_{p^d}) = 2^{t(d)−1}` at `d=1` against the enumerated count.

H-formula and H-k hold: every named model is type `2+3`, `k=6`,
predicted `#Jac[2](F_{p^6})=16`. H-fp2 is false (predicted 4, not 16).
H-5 holds on `p=11` `(3,4)` (`#Jac=90`). H-img was not attempted.

## Replay

```
cargo test --release --manifest-path research/hecdlp_theta2_ext_20261210/Cargo.toml
cargo run --release --manifest-path research/hecdlp_theta2_ext_20261210/Cargo.toml -- --out research/hecdlp_theta2_ext_20261210
```

Receipt `receipts/theta2_ext.json`
(`3cb06d6e9e31a722f7743837e4e514dfe9980028d3c73280be2f2c5e165d32b9`).

## Artifacts

- `PROTOCOL.md`, `seeds.json` — frozen before outcomes
- `src/lib.rs` — `F_p` factorisation, `t(d)`, `k`
- `receipts/theta2_ext.json` — counts
- `figures/theta2_ext.svg` — predicted `#Jac[2]` at `F_p`, `F_{p^2}`, `F_{p^k}`
- `REPORT.md`, `RESULTS.md`, `REPORT.pdf`

## Sources checked (KB)

KB unavailable (`scripts/research-kb`: no executable; no MCP).
Fallback: Cosset `RESULTS.md` (PR #7649),
`isogeny_algos/docs/SURVEY.md` (odd `(ℓ,ℓ)` unimplemented),
`problems/cosset-robert-theta2-split-quintics.md`.
