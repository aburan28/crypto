# Index-calculus benchmark (Koblitz, a=0)

Measured run of the repository's index-calculus producers against the frozen
batched-rho control, on the admitted rungs. **Scope: public synthetic /
known-answer fixtures only.** These are timing measurements, not ledger
promotions, not beat claims, and not security claims; per-fixture L here is
far below the L>=1,024 the ledger requires for any `vs_rho` promotion.

## Environment

- Host: Adams-MBP-4 (Apple M4 Pro, 14 cores, arm64), macOS 27.2
- Build: `cargo build --release --example koblitz_rank_fixture --example koblitz_rho_fixture`
  (repo commit cb2a04cd5 + working-tree repair of `examples/koblitz_rank_fixture.rs`,
  which had an unclosed delimiter and misplaced `//!` inner doc comments at HEAD)
- Date: 2026-12-31 (UTC); seeds 1000+n; `signed_expanded` / `independent` /
  `pair_pair_16` IC arm; `signed_frobenius` `packed` rho arm, eta 1/2
- Raw producer rows: /tmp/ic_bench.jsonl (rho), /tmp/ic_bench_ic.jsonl (IC)

## Results

| n | fixtures L | rho total (ms) | rho walk (ms) | IC setup (ms) | IC collect (ms) | IC solve (ms) | IC charged total (ms) | factor base | terminal rank | IC wall (s) |
|---|---|---|---|---|---|---|---|---|---|---|
| 7 | 16 | 0.9 | 0.1 | 0.1 | 0.6 | 0.0 | 0.8 | 14 | 2 | 0.24 |
| 13 | 16 | 6.2 | 0.5 | 0.2 | 1.0 | 0.0 | 1.2 | 26 | 2 | 0.23 |
| 19 | 8 | 7.9 | 1.2 | 0.3 | 2.2 | 0.0 | 2.5 | 76 | 3 | 0.33 |
| 23 | 8 | 11.1 | 3.2 | 1.2 | 3.6 | 0.0 | 4.8 | 230 | 6 | 0.26 |
| 37 | 4 | 24.6 | 17.7 | 21.5 | 17.1 | 0.0 | 38.6 | 888 | 13 | 0.33 |
| 41 | 4 | 1,741.8 | 1,729.2 | 9,239.6 | 820.9 | 2.9 | 10,060.5 | 11,890 | 146 | 13.26 |
| 53 | 2 | 4,253.6 | 4,241.8 | 147,962.2 | 10,499.5 | 51.8 | 158,461.7 | 39,856 | 377 | 168.61 |

- rho columns are sums over the L fixtures (`total_ms` includes per-fixture
  setup; `walk_ms` is the pure walk). All rho fixtures recovered and verified.
- IC columns are the producer's own phase timers from the final
  `relation_rank_summary`: `setup_ms` (factor-base + support tables),
  `collection_ms` (relation collection), `linear_solve_ms`,
  `charged_total_ms` (charged end-to-end). `factor base` is the number of
  point-defined base points; `terminal rank` the certified terminal rank.
  Every run reports `all_relations_group_verified` and reference validation.

## Scaling notes

- IC setup dominates: 21 ms at n=37 -> 9.2 s at n=41 -> 148 s at n=53,
  tracking the factor-base growth (888 -> 11,890 -> 39,856 points).
  Relation collection is 17 ms / 0.82 s / 10.5 s over the same rungs.
- Rho walk cost grows as expected with group size: 17.7 ms (n=37, L=4) ->
  1.73 s (n=41) -> 4.24 s (n=53, L=2).
- Admitted rungs are limited by construction (`matches!(n, 7|11|13|17|19|23|37|41|53)`
  in `rank.rs`, and the rho fixture's frozen-rung check rejects 11 and 17
  whose a=0 group orders are smooth).

## Infra notes (fixed en route)

- `examples/koblitz_rank_fixture.rs` at HEAD did not compile: unclosed
  delimiter in `main()` (dead pre-refactor body) plus inner `//!` doc
  comments after item declarations. Repaired in the working tree.
- The SMB-mounted checkout needs `CARGO_INCREMENTAL=0` (no file locking).
- Autolab smoke beat `smoke.koblitz.vs_rho.n13` currently ends in
  `PAIRING_FAILURE` (producers draw independent fixture seeds, so the
  same-public-point pairing cannot match); consistent with the protocol's
  own `primary_speedup_blocker` note. Producers were therefore benchmarked
  directly.
