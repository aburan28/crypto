# Executable Cosset–Robert Algorithm 4.3 over `F_{p^6}` (toy primes)

Study id `hecdlp_cosset_33_exec_20261210`. Protocol v1 frozen in
`PROTOCOL.md` before the run. Every number `[pcc:unverified]`.

Follow-up to `research/hecdlp_cosset_fp6_20261210/` (PR #7658).
Authorized academic census on public toy primes `p∈{5,7,11,13}` plus
the published Example 4.4 control `p=109`. Not a discrete-log solver,
not a matched-ρ comparison, not a genus-3 P2 evaluation.

## What this is

Algorithm 4.3 (ker-F sum for `3=0²+1²+1²+1²`) is implemented. Example
4.4 identities that do not need affine lifts hold. Laboratory level-2
doubling does not reproduce `2.zP=λ1⁴(100:23:71:98)`, so H-ctrl (image
null) is not replayed. Named-model H-img is attempted and recorded
false. The missing step is named: Riemann (4) affine differential
addition and Mumford→level-2 theta (Appendix A.4) over `F_{p^6}`.

H-enum, H-pos, H-neg, H-theta2 hold. H-ctrl/H-img/H-desc false.

## Replay

```
cargo test --release --manifest-path research/hecdlp_cosset_33_exec_20261210/Cargo.toml
cargo run --release --manifest-path research/hecdlp_cosset_33_exec_20261210/Cargo.toml -- --out research/hecdlp_cosset_33_exec_20261210
```

Receipt `receipts/cosset_33_exec.json`
(`3b6aca4fbfe825e823e77963d47e44ec3b03ffe7932e47d343da619de48b47d8`).

## Artifacts

- `PROTOCOL.md`, `seeds.json` — frozen before outcomes
- `src/lib.rs` — Algorithm 4.3, Example 4.4 identities, named-model attempt
- `receipts/cosset_33_exec.json` — counts
- `figures/cosset_33_exec.svg` — attempted vs product
- `REPORT.md`, `RESULTS.md`, `REPORT.pdf`

## Sources checked (KB)

KB unavailable (`scripts/research-kb`: no executable; no MCP).
Fallback: eprint 2011/143, PR #7658, `isogeny_algos/src/theta.rs`.
