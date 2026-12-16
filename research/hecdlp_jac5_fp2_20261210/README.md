# `Jac[5](F_{p^2})` on `p=11` `(3,4)` (toy primes)

Study id `hecdlp_jac5_fp2_20261210`. Protocol v1 frozen in
`PROTOCOL.md` before the run. Every number `[pcc:unverified]`.

Follow-up to `research/hecdlp_jac5_p11_20261210/` (PR #7654).
Authorized academic census on public toy primes only. Not a discrete-log
solver, not a matched-ρ comparison, not a genus-3 P2 evaluation.

## What this is

PR #7654 found `Jac[5](F_p)` cyclic of order 5 on isotropic `p=11`
`(3,4)`. This crate enumerates reduced Mumford divisors over `F_{p^2}`,
checks the count against Honda–Tate `#E1(F_{p^2}) #E2(F_{p^2})`, and
counts `[5]D=0` by Cantor. Odd `(5,5)` formulae are unimplemented
(`isogeny_algos/docs/SURVEY.md`).

H-enum, H-pos, H-neg, and H-mu5 hold. H-val25 is false:
`25 ∤ 14580`. H-rank2 is false: the target has `#Jac[5](F_{p^2})=5`
(`F_5`-rank 1). H-iso is vacuously true at rank ≤ 1. H-kernel is false.
H-img was not attempted.

## Replay

```
cargo test --release --manifest-path research/hecdlp_jac5_fp2_20261210/Cargo.toml
cargo run --release --manifest-path research/hecdlp_jac5_fp2_20261210/Cargo.toml -- --out research/hecdlp_jac5_fp2_20261210
```

Receipt `receipts/jac5_fp2.json`
(`c560d321c125c8aaa81a48ca11dfa5188e6e2d2c1a07f3c6346fc17a1d9d543a`).

## Artifacts

- `PROTOCOL.md`, `seeds.json` — frozen before outcomes
- `src/lib.rs` — Cantor over `F_{p^2}`, `[5]D`, rank
- `receipts/jac5_fp2.json` — counts
- `figures/jac5_fp2.svg` — `#Jac[5](F_{p^2})` versus 25
- `REPORT.md`, `RESULTS.md`, `REPORT.pdf`

## Sources checked (KB)

KB unavailable (`scripts/research-kb`: no executable; no MCP).
Fallback: PR #7654 RESULTS, `isogeny_algos/docs/SURVEY.md`,
Honda–Tate `#E(F_{p^2}) = p^2+1-(t^2-2p)`.
