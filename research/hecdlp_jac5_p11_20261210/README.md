# `Jac[5](F_p)` on `p=11` `(3,4)` (toy primes)

Study id `hecdlp_jac5_p11_20261210`. Protocol v1 frozen in
`PROTOCOL.md` before the run. Every number `[pcc:unverified]`.

Follow-up to `research/hecdlp_theta2_ext_20261210/` (PR #7651).
Authorized academic census on public toy primes only. Not a discrete-log
solver, not a matched-ρ comparison, not a genus-3 P2 evaluation.

## What this is

PR #7651 found `5 | #Jac=90` on isotropic `p=11` `(3,4)`. This crate
counts `Jac[5](F_p)` by Cantor `[5]D=0` and, if rank ≥ 2, the Weil
pairing `e_5`. Odd `(5,5)` formulae are unimplemented
(`isogeny_algos/docs/SURVEY.md`).

H-pos and H-neg hold. H-rank2 is false: the target has `#Jac[5]=5`
(`F_5`-rank 1). H-iso is vacuously true at rank ≤ 1. H-kernel is false.
H-img was not attempted.

## Replay

```
cargo test --release --manifest-path research/hecdlp_jac5_p11_20261210/Cargo.toml
cargo run --release --manifest-path research/hecdlp_jac5_p11_20261210/Cargo.toml -- --out research/hecdlp_jac5_p11_20261210
```

Receipt `receipts/jac5.json`
(`f1d4ef6b44f2103b929b132dfd09653c7de277c473779de6188cd34364bda69c`).

## Artifacts

- `PROTOCOL.md`, `seeds.json` — frozen before outcomes
- `src/lib.rs` — `[5]D`, rank, `e_5`
- `receipts/jac5.json` — counts
- `figures/jac5.svg` — `#Jac[3]` vs `#Jac[5]`
- `REPORT.md`, `RESULTS.md`, `REPORT.pdf`

## Sources checked (KB)

KB unavailable (`scripts/research-kb`: no executable; no MCP).
Fallback: PR #7651 RESULTS, `isogeny_algos/docs/SURVEY.md`,
PR #7648 Weil pairing for `Jac[3]`.
