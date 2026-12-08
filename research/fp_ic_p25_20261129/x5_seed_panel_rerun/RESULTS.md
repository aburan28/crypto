# X5 result: matched rho seed panel on the B677 fixture, rerun with the current IC source

Development check on the shared 4-core container, 2026-11-29 07:43Z, while the X2 F4 runs occupied about three cores: wall and CPU times are contended; counted group additions are not. Every number is `[pcc:unverified]`.

## What ran
`run_panel.py` here is a copy of the frozen runner of `research/prime31_graph_ecdlp_20261123/evidence/beat-rho-seed-panel-20261128/` with three amendments, all made before the run: (1) the IC arm is the binary built tonight from the current `native/mitm_four_fast.rs` on main (SHA-256 `736a77fa9c2db844…`, recorded in `results/manifest.json`), not the frozen `098c6d3c…` the original panel asserted, so the source-hash assertion became a recorded hash; (2) the panel's own source files are read from the original directory; (3) the local `rustc` is recorded. Seeds, arms, the interleaved order (IC/rho, then rho/IC) and the A/A repeat of rho seed 0 are unchanged. Raw stdout (gzip), stderr and `records.jsonl` are under `results/`.

## Results
| quantity | IC (m = 4 pair spectrum, 4 threads) | rho (negation, seeded, 1 thread) |
|---|---|---|
| recovered scalar, independent replay | 987654321, 8/8 pass | 987654321, 8/8 pass |
| counted group additions | 10,987,751 (identical in all 8 runs; 10,068,344 probes) | median 25,643 (range 14,433 to 76,489) |
| CPU time, median | 0.0625 s | 0.0113 s |
| process wall, median of paired ratio IC/rho | 5.37 (range 2.47 to 7.00) | |
| peak RSS, median | 17.2 MB | 17.2 MB |

- A/A: rho seed 0 repeated gives identical additions (33,775), steps (33,211) and distinguished points (247). Pass.
- IC/rho counted additions = 10,987,751 / 25,643 = 428 at the panel median. The earlier "243x" in the ledger used a single weaker rho run (45,177 additions); against this seed panel the ratio is larger.
- Section 5a band. IC's unpriced native work: one hash/Bloom lookup per probe (10,068,344) and the dense mod-n rank on 506 factor-base columns (at most f^3/3 = 4.3e7 ring operations; the binary does not emit this counter, so this is the ledger's upper bound) plus graph elimination (not counted, small). Rho's unpriced work: one canonicalisation per step and 247 distinguished-point inserts. Priced at 0, 0.1 and 1 GAE per operation, IC costs about 1.1e7, 1.6e7 and 6.4e7 GAE against rho's about 2.6e4, 2.8e4 and 5.1e4 (derived): the order holds across the band at every price, with IC 428x, about 570x and about 1,250x more.

## Decision (fixed wording)
IC/rho additions = 428; wall ratio median = 5.4 [2.5, 7.0]; the order holds across the band. The current m = 4 pair-spectrum pipeline does not beat matched rho at p = 2^31 - 1 in counted work, and its wall-time showing comes from 4-thread SIMD batching of a linear-cost probe, not from a lower operation count.

Replay: the panel was run a second time under `tools/benchrec.py run` (output `results_replay/`); every counted field of all 17 records (scalars, IC probes, rows and queries, rho walks, steps, additions, cycles, distinguished points) is identical to the first run. Benchmark record: `benchmarks/records/20261129T0744Z-fp-ic-p25-x5-seed-panel.json` (raw files hashed; the artifact-store upload needs AWS credentials this container lacks).
