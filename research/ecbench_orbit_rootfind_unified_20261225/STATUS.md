# Status, 2026-12-27

The five-curve comparison of PROTOCOL.md has been **run locally** (L0, counted cost) and is reported in `REPORT.md` / `REPORT.pdf`: **no improvement**; the m = 3 unified method costs 1.2x to 3.2x the m = 2 baseline in counted S on all five curves. The session is a `diagnostic` curve policy, so it is not `vs_rho` claim evidence.

## Verified on this base (current `main`)

| Check | Outcome |
|:--|:--|
| Five sessions: records verified | 3,840 of 3,840 |
| `ecbench verify --replay-all` on each session (patched binary) | 3,072 replays reproduced, 0 problems (`audits/`) |
| Baseline binary vs patched binary on the same child input, 576 planned IC executions (n=13, n=17, first 128 seqs of n=19) | 576 of 576 reports identical, wall-clock fields removed |
| Whole-process Callgrind instructions, one frozen target, m = 3, generator orbit | n=13: 5,116,337 to 5,130,644 (+0.3%); n=23: 8,336,310 to 7,613,212 (-8.7%); counted cost and recovered logarithm identical |
| `sort_entries_by_key_then_pair` and its test, extracted verbatim into a standalone crate | passes |

## Not checked

- The in-crate unit tests (`packed_entry_sort_is_the_tuple_sort`, `batched_m3_scan_is_the_one_add_per_k_loop_with_the_same_ledger`): the lib test build is killed by the container's memory limit (rustc over 13 GB) in release, debug and debug without debuginfo.
- Replays of older committed sessions: their `records.jsonl` live in the artifact store, which this session cannot read.
- Wall time, isolation, independent replay, any validation under the 2026-10-19 gate.
- Gates skipped by owner instruction ("locally", 2026-12-27): the S3 resume checkpoint and the benchmark record (no S3 upload token in this session).
