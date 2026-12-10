# HLP glue into no-`Δ=0` split classes (toy primes)

Study id `hecdlp_glue_split_class_20261209`. Protocol v1 frozen in
`PROTOCOL.md` before the run. Every number `[pcc:unverified]`.

Follow-up to `research/hecdlp_bad_isogeny_class_20261209/` (PR #7600) and
`research/hecdlp_richelot_split_walk_20261209/` (PR #7619). Authorized
academic glue on public toy primes only. Not a discrete-log solver, not
a matched-ρ comparison, not a genus-3 P2 evaluation.

## What this is

A Honda–Tate class that splits as `E1 × E2` is already bad for HECDLP.
The Richelot walk found that most split odd quintics without an
even-sextic witness have no `F_p`-rational quadratic splitting. This
crate asks the reverse: whether Howe–Leprévost–Poonen glue of two
elliptic curves with full `F_p`-rational 2-torsion produces a model in
those classes.

H-glue is false: `0` hits on `12+20+30+42` target classes. Every accepted
glue is an even-sextic translate.

## Replay

```
cargo test --release --manifest-path research/hecdlp_glue_split_class_20261209/Cargo.toml
cargo run --release --manifest-path research/hecdlp_glue_split_class_20261209/Cargo.toml -- --out research/hecdlp_glue_split_class_20261209
```

A second run byte-matched `receipts/glue.json` in this session
(`210196813706017ef6921937d874a238c38b644feff54023747e72e84803444a`).

## Artifacts

- `PROTOCOL.md`, `seeds.json` — frozen before outcomes
- `src/lib.rs` — HLP glue over `u64`, exhaustive 3-split pairs
- `receipts/glue.json` — counts
- `figures/glue_hits.svg` — hit/miss bars
- `REPORT.md`, `RESULTS.md`, `REPORT.pdf`

## Sources checked (KB)

KB unavailable (`scripts/research-kb` has no executable; no MCP).
Fallback: census `RESULTS.md` (PR #7600), walk `RESULTS.md` (PR #7619),
`isogeny_algos/src/genus2.rs` (`glue`),
`problems/smith-kernel-isogeny-class-walk.md` (left open).
