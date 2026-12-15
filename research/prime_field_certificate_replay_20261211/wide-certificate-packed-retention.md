# Packed retention for periods longer than 256 rows

The continuation can now retain period 257 or 263 alongside a smaller proved period. The two blocks share the existing 6,144-byte reserve. The input span stays at 18,576 bytes, so the combined staging array remains 24,720 bytes.

## Proof and placement

The refill path first checks the existing period hints and then runs a scan limited to 263 rows and 32 matching anchors. It probes from row four, beyond possible changes at the start of either repeated prefix. A full 512-row record cannot hold two complete periods of 257 or 263 rows, so the aligned seed starts at row zero. The reader proves every seed row and compares the complete record against the verified seed at phase zero. It checks each difference arithmetically, up to the existing four-row bound for aligned seeds. A later record inherits a relation only from a byte-identical row in the same validated table and field. A candidate that exceeds the difference budget falls through to the ordinary verifier.

A proposal must fit alongside the most recently matched slot and pass the complete record proof before any placement changes. The kept slot retains its phase and step. The reader moves that block with `memmove` before copying the new proof from the disjoint input span. The kept block can shift by as little as 12 bytes, with the old and new spans overlapping. A rejected proposal preserves both slots, and a refill permits at most one proposal.

The packed reader and the aligned control share the same entry function and select their continuation at handoff. The aligned continuation matches #163 byte for byte in `.text` and `.text.unlikely`. GCC reports a 30,688-byte shared entry frame and a 368-byte packed continuation frame. The entry frame grew by 16 bytes while keeping the staging array fixed. [Prior aligned refresh](wide-certificate-half-record-refresh.md)

## Matched measurements

Each 16-record fixture opens with two groups of 97, 97, 97, 128 or 128, 128, 128, 97. The last eight records alternate that group's first period with 257 or 263. For a period of *s*, the inputs change rows 0 and *s*, or rows 0 and *s* + 3. The comparison uses 61-, 62-, and 63-bit fields with seeds 133–135.

Three serial runs on CPU 2 timed the packed reader, the shared-entry aligned control, and a separate build of #163 at `838c1c7` on identical warm files. Each observation is the median of 15 rotating groups of 24 decisions and includes opening the file, hashing, point membership, framing, reads, and replay. The host used CPython 3.12.14 and GCC 14.2.0 on an Intel Xeon Platinum 8573C. The table gives the range across the three fields of pooled times and paired throughput ratios. Each pooled field cell aggregates nine run-and-seed observations. The affine and UBSan suites ran on other pinned cores during these passes.

| Third period | First period and changed rows | #163, µs | Packed, µs | Throughput ratio vs. #163 |
| ---: | --- | ---: | ---: | ---: |
| 257 | 97, rows 0 and period | 63.939–64.463 | 34.680–35.141 | 1.815–1.843× |
| 257 | 97, rows 0 and period + 3 | 63.578–64.123 | 35.140–35.370 | 1.817–1.846× |
| 257 | 128, rows 0 and period | 64.139–64.350 | 34.806–35.116 | 1.809–1.838× |
| 257 | 128, rows 0 and period + 3 | 63.817–64.593 | 34.896–35.579 | 1.797–1.837× |
| 263 | 97, rows 0 and period | 63.668–64.006 | 34.886–35.142 | 1.804–1.827× |
| 263 | 97, rows 0 and period + 3 | 63.557–64.611 | 35.023–35.321 | 1.800–1.833× |
| 263 | 128, rows 0 and period | 64.057–64.608 | 35.185–35.515 | 1.802–1.837× |
| 263 | 128, rows 0 and period + 3 | 63.337–64.314 | 35.364–36.037 | 1.800–1.824× |

The 24 target cells reached **1.797–1.846×** pooled throughput against #163 and **1.785–1.833×** against the shared-entry control. Each pooled ratio is the median of paired baseline-to-candidate timing ratios. The uncapped controls include switching, fixed-period, sparse, dense, unrelated, and unique workloads. The lowest median in any individual uncapped run was 0.968× against #163.

| Control suite | Field and workload cells | Lowest ratio vs. #163 | Lowest ratio vs. shared-entry control |
| --- | ---: | ---: | ---: |
| All uncapped controls | 207 | 0.978× | 0.975× |
| 12,378-byte cap | 12 | 0.997× | 0.983× |
| 18,558-byte cap | 12 | 0.999× | 0.994× |
| Period 173 | 12 | 1.002× | 0.989× |
| Period 255 | 12 | 0.990× | 0.990× |
| Period 256 | 12 | 0.998× | 0.988× |

## Exact checks

The affine and UBSan checks cover short bodies around the discovery boundary, partial tails and invalid sums both inside and after the first complete period. Tests exercise each original slot as the kept partner and the rejection of a second long period on a later refill. An instrumented UBSan run compared all reserve bytes and slot metadata before and after failed proofs and failed capacity checks, checked kept bytes during overlap in both initial orientations, and observed one failed proposal when two candidates shared a refill. Full and truncated streams through a nonseekable pipe with 4,079-byte writes agreed with the affine oracle. All 53 repository Python unit tests passed.

The reserve holds at most 512 retained rows. Keeping periods 257 and 263 together would require 520 rows. The follow-up will test whether the reader can reclaim at most 168 bytes from input staging only after a new proof passes, while preserving unread bytes and the 24,720-byte combined bound.

## Reproduction

The bundled benchmark reports `half_window_period_us` and `packed_window_period_us` in the same process. Repeat the cap commands three times and pool paired sample ratios across seeds and runs. For the independent control, compile the last reader from `838c1c7` with the same `compile_checks` flags, then time it alongside the last two readers from this version using the grouping above.

```sh
for cap in 0 12378 18558; do
  taskset -c 2 python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py --read-ahead --timing-chunk-cap "$cap"
done
for cap in 0 12378 18558; do
  python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py --read-ahead --sanitize --checks-only --timing-chunk-cap "$cap"
done
```
