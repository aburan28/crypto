# `#Jac(F_{p^4})` 5-valuation on `p=11` `(3,4)` (toy primes)

Study id `hecdlp_jac5_fp4_20261210`. Protocol v1 frozen in
`PROTOCOL.md` before the run. Every number `[pcc:unverified]`.

Follow-up to `research/hecdlp_jac5_fp2_20261210/` (PR #7656).
Authorized academic census on public toy primes only. Not a discrete-log
solver, not a matched-ρ comparison, not a genus-3 P2 evaluation.

## What this is

PR #7656 found `Jac[5](F_{p^2})` cyclic of order 5 on isotropic `p=11`
`(3,4)`. This crate computes `#Jac(F_{p^k})` from Honda–Tate traces via
the Frobenius-power recurrence and records the 5-valuation at `k=4`.
Reduced Mumford enumeration over `F_{p^4}` is out of bound.

H-enum, H-pos, H-neg, and H-mu5 hold. H-val25 is false:
`25 ∤ 216133920` (`v_5=1`). H-rank2 is false: rank ≤ 1 over
`F_{p^4}`. H-iso is vacuously true at rank ≤ 1. H-kernel is false.
H-img was not attempted.

## Replay

```
cargo test --release --manifest-path research/hecdlp_jac5_fp4_20261210/Cargo.toml
cargo run --release --manifest-path research/hecdlp_jac5_fp4_20261210/Cargo.toml -- --out research/hecdlp_jac5_fp4_20261210
```

Receipt `receipts/jac5_fp4.json`
(`7fc1d883381b98167db7c10b70d5913ec95ae9ebf92fef4b3d66e9a4d0fb71c8`).

## Artifacts

- `PROTOCOL.md`, `seeds.json` — frozen before outcomes
- `src/lib.rs` — trace recurrence, `#Jac(F_{p^k})`, 5-valuation
- `receipts/jac5_fp4.json` — counts
- `figures/jac5_fp4.svg` — `v_5(#Jac(F_{p^4}))` versus 2
- `REPORT.md`, `RESULTS.md`, `REPORT.pdf`

## Sources checked (KB)

KB unavailable (`scripts/research-kb`: no executable; no MCP).
Fallback: PR #7656 RESULTS, Honda–Tate `#E(F_{p^k})=p^k+1-a_k`.
