# Status, 2026-12-25 (no result claimed)

The five-curve comparison of PROTOCOL.md has **not been run**. It is an experiment run: it needs the resume checkpoint in S3 (no upload token in this session) and a benchmark record, or the isolab-eks route (its MCP server failed to connect here). Nothing below is a result of that protocol.

## Checked on this base (current `main`), diagnostic only

| Check | Outcome |
|:--|:--|
| Same child input through the baseline binary and the patched binary, every planned IC execution of the unified specs: K0 n=13 (256), K1 n=17 (256), K0 n=19 first 128 seqs (64) | 576 of 576 reports identical once wall-clock fields are removed |
| Whole-process Callgrind instructions, one frozen target, `mitm-frobenius-layout-counted:m=3`, generator orbit | n=13 (1 column): 5,116,337 to 5,130,644 (+0.3%); n=23 (3 columns): 8,336,310 to 7,613,212 (-8.7%); counted cost and recovered logarithm identical in both |
| `sort_entries_by_key_then_pair` and its test, extracted verbatim into a standalone crate | passes (packed, 1-point, unpackable widths, serial and parallel, over-wide key falls back) |

## Not checked

- The in-crate unit tests (`packed_entry_sort_is_the_tuple_sort`, `batched_m3_scan_is_the_one_add_per_k_loop_with_the_same_ledger`): the lib test build is killed by the container's memory limit (rustc over 13 GB) in release, debug and debug-without-debuginfo.
- Replays of committed sessions: their `records.jsonl` live in the artifact store, which this session cannot read.
- Wall time, isolation, any comparison with rho under the frozen protocol, independent replay.
