# Rotating templates with repeated complete rows

PR #170 recovers crowded first-index anchors. The complete-row budget still reaches 32 when many full rows coincide. This checkpoint examines that remaining case.

Two distinct templates of period 257 or 263 each use 96 copies of the same complete row, interleaved with unique rows. The two templates share only the repeated row. Each appears in the 16-record schedule A,A,A,B twice, followed by A,B four times. Record `i` rotates by `2 * (43 * i % 94)`. The second record's valid phase lies beyond 43 complete-row matches in the first template. The variants change row 1 and either row `period + 1` or `period + 3`. All three field widths and read caps use the same fixture definition.

## Independent baseline

The reader from PR #170 at `103ffdb` ran in a separate build using GCC 14.2.0 and CPython 3.12.14 on CPU 2. Each opening observation was the median of 15 groups of eight decisions on warm files. The table gives the range in microseconds per stream across seeds 133–135.

| Period | Other changed row | Bits | Uncapped | 12,378 bytes | 18,558 bytes |
| --- | --- | ---: | ---: | ---: | ---: |
| 257 | period + 3 | 61 | 46.218–58.208 | 55.820–58.875 | 58.410–61.372 |
| 257 | period + 3 | 62 | 46.047–48.548 | 55.387–66.006 | 56.307–59.492 |
| 257 | period + 3 | 63 | 45.930–48.336 | 57.501–58.565 | 54.302–56.712 |
| 257 | period + 1 | 61 | 46.127–50.958 | 57.117–59.935 | 54.588–66.994 |
| 257 | period + 1 | 62 | 46.281–49.439 | 55.422–59.269 | 56.511–57.237 |
| 257 | period + 1 | 63 | 46.130–48.954 | 55.538–63.764 | 54.344–58.888 |
| 263 | period + 3 | 61 | 48.397–49.278 | 55.638–60.317 | 56.880–59.488 |
| 263 | period + 3 | 62 | 47.747–48.857 | 57.994–66.737 | 56.372–57.364 |
| 263 | period + 3 | 63 | 49.627–51.199 | 55.681–60.182 | 54.568–64.587 |
| 263 | period + 1 | 61 | 48.317–53.439 | 55.513–59.734 | 54.547–59.442 |
| 263 | period + 1 | 62 | 49.188–54.765 | 55.446–57.746 | 57.156–57.590 |
| 263 | period + 1 | 63 | 46.260–54.448 | 55.679–58.666 | 54.670–57.299 |

The separate UBSan build agreed with affine replay for the complete, short, invalid, and partially framed cases at all caps and field widths. The verifier sources at the fixture checkpoint `28baf2b` are identical to the baseline sources. Run the bundled `wide-certificate-streaming.py` with `--read-ahead --timing-chunk-cap CAP` and select `repeat257-*` and `repeat263-*` to reproduce those workloads.

## Matched verification results

The matched run alternated binaries within each of 15 groups of 24 decisions per observation. The source at `103ffdb` and the candidate used the same flags and warm files on CPU 2. One pooled field and workload cell contains nine paired observations across three seeds and three passes. Each timing includes open, hashing, membership, framing, reads, and replay.

| Read mode | Shared period | Changed rows | #170, µs | Complete-pair filtering, µs | Throughput ratio |
| --- | ---: | --- | ---: | ---: | ---: |
| Uncapped | 257 | 1 and period + 1 | 48.241–48.931 | 30.193–30.696 | 1.563–1.613× |
| Uncapped | 257 | 1 and period + 3 | 48.709–49.488 | 30.426–31.268 | 1.545–1.600× |
| Uncapped | 263 | 1 and period + 1 | 49.120–49.900 | 30.747–31.067 | 1.591–1.597× |
| Uncapped | 263 | 1 and period + 3 | 49.290–49.428 | 31.190–32.056 | 1.560–1.598× |
| 12,378 bytes | 257 | 1 and period + 1 | 58.295–59.556 | 27.805–28.300 | 2.069–2.134× |
| 12,378 bytes | 257 | 1 and period + 3 | 58.536–59.669 | 27.964–28.757 | 2.048–2.111× |
| 12,378 bytes | 263 | 1 and period + 1 | 58.767–59.243 | 27.761–28.096 | 2.101–2.122× |
| 12,378 bytes | 263 | 1 and period + 3 | 59.089–59.722 | 27.868–28.117 | 2.109–2.119× |
| 18,558 bytes | 257 | 1 and period + 1 | 57.953–59.185 | 27.241–27.488 | 2.119–2.134× |
| 18,558 bytes | 257 | 1 and period + 3 | 57.730–58.376 | 27.437–28.048 | 2.118–2.122× |
| 18,558 bytes | 263 | 1 and period + 1 | 57.552–58.942 | 27.997–28.418 | 2.042–2.075× |
| 18,558 bytes | 263 | 1 and period + 3 | 58.036–59.040 | 28.388–29.235 | 1.977–2.079× |

All 36 target cells reached **1.545–2.134×** pooled throughput against PR #170. Each pooled ratio is the median of paired baseline-to-candidate, per-batch timings. The lowest individual control median was 0.917×. Individual control medians below 0.95× totaled 19.

| Control suite | Field and workload cells | Lowest pooled ratio vs. #170 |
| --- | ---: | ---: |
| Uncapped workloads | 291 | 0.965× |
| 12,378-byte capped controls | 72 | 0.983× |
| 18,558-byte capped controls | 72 | 0.961× |

## Search bounds and exact verification

The long retained replay search examines at most one rotation of offsets and tests the complete row pair at each viable offset. A first-row match with a different neighbor can no longer exhaust the long scan. Each pair search still proposes at most one phase, and sparse replay checks every unmatched row before accepting the record. Same-period admission screens each shift with a complete pair and allows at most 32 full seed comparisons. Reaching the limit or finding an exact duplicate declines the candidate. The short-period search retains its earlier bound.

The reader still performs one discovery attempt per actual refill and proves the complete seed and record before changing the retained templates. Pair comparisons use the existing wrap-aware helper and require no staging beyond the 24,720-byte array. Ambiguous complete pairs can still propose an invalid phase. Exact replay detects the mismatch and uses the ordinary verification path.

The instrumented UBSan probe found the phase after 43 equal rows with both the prefix and third-pair searches. It proved installation and later reuse of both slots, rejected exact rotated duplicates, and verified unchanged staged bytes, slot metadata, and cursors when admission failed. A 48-copy pair fixture exhausted the 32 full-rotation checks. Invalid sums, false hints with five changed neighbors, overlap, short records, and partial pipe reads agreed with the affine oracle at all caps and field widths. All three full affine and UBSan suites and all 53 unit tests passed. Reproduce the full checks with `--read-ahead --sanitize --checks-only --timing-chunk-cap CAP` for each of `0`, `12378`, and `18558`.

## Next checkpoint

Recover selective alignment when the complete pairs themselves repeat. Use an additional disjoint pair or row to distinguish viable phases, with exact fallback if the phase remains ambiguous. Predeclare both the same-period duplicate and replay ambiguity in the next fixture.
