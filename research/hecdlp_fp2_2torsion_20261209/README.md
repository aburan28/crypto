# Richelot `(2,2)` using 2-torsion over `F_{p^2}` (toy primes)

Study id `hecdlp_fp2_2torsion_20261209`. Protocol v1 frozen in
`PROTOCOL.md` before the run. Every number `[pcc:unverified]`.

Follow-up to `research/hecdlp_bad_isogeny_class_20261209/` (PR #7600),
`research/hecdlp_richelot_split_walk_20261209/` (PR #7619), and
`research/hecdlp_glue_split_class_20261209/` (PR #7623). Authorized
academic walk on public toy primes only. Not a discrete-log solver, not
a matched-ρ comparison, not a genus-3 P2 evaluation.

## What this is

A Honda–Tate class that splits as `E1 × E2` is already bad for HECDLP.
The `F_p`-Richelot walk and HLP glue both missed the no-`Δ=0`
no-even-sextic odd quintics. This crate asks whether a quadratic
splitting **over `F_{p^2}`** exhibits a `Δ = 0` product kernel, and
whether that kernel is Galois-stable.

H-fp2 is false: `0` hits on `12+20+30+42` target classes, including an
extra scan of every quintic in those classes. Models are typically type
`2+3` over `F_{p^2}`.

## Replay

```
cargo test --release --manifest-path research/hecdlp_fp2_2torsion_20261209/Cargo.toml
cargo run --release --manifest-path research/hecdlp_fp2_2torsion_20261209/Cargo.toml -- --out research/hecdlp_fp2_2torsion_20261209
```

A second run byte-matched `receipts/fp2.json` in this session
(`854f04405c06f86184da91dfc204ef4c3f51023715a0bc533a5dbc1cddd717e1`).

## Artifacts

- `PROTOCOL.md`, `seeds.json` — frozen before outcomes
- `src/lib.rs` — `F_{p^2}` arithmetic, Richelot `Δ`, Galois stability, split cubics
- `receipts/fp2.json` — counts
- `figures/fp2_hits.svg` — hit/miss bars
- `REPORT.md`, `RESULTS.md`, `REPORT.pdf`

## Sources checked (KB)

KB unavailable (`scripts/research-kb` has no executable; no MCP).
Fallback: glue `RESULTS.md` (PR #7623), walk `RESULTS.md` (PR #7619),
census `RESULTS.md` (PR #7600), `isogeny_algos/src/genus2.rs`
(`richelot`, `split`, `Zp2`),
`problems/smith-kernel-isogeny-class-walk.md` (left open).
