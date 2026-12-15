# Retaining two long periods within fixed staging

The uncapped reader can retain the proved 257-row and 263-row blocks together. They require 6,240 bytes, so they move the boundary between input and retained data by 96 bytes. The combined staging array remains 24,720 bytes. The bound on a boundary change is 168 bytes for two blocks of at most 263 rows each.

## Placement proof

After pulling a complete record, the unread interval runs from the current input cursor to the end of staged input. The complete candidate seed lies in the consumed prefix. The bounded discovery scan proposes one period per refill, and the reader calculates the largest permitted input span that leaves room for both blocks. It can retain the current boundary if there is already room.

If the staged input crosses the proposed boundary, the complete seed and unread suffix must fit together below it. The reader proves the candidate's seed arithmetically and checks the complete record against that seed, verifying every differing row. Only after the checks pass does it move the seed to the start of staging and compact the unread suffix immediately after it. The seed's destination lies within consumed input, so the first move preserves the unread source. The second move uses overlap-safe copying and preserves all bytes, including partial framing. The cursor then points just beyond the seed.

The kept block still lies in its old reserve. The reader moves it to the new reserve before copying the candidate, with overlap-safe movement of the kept bytes. The slot predictor and seed type for the kept block travel with it. A failed proof or capacity check preserves the staged bytes, input cursors, and retained slots. A successful move leaves the refill count unchanged. [Prior packed retention](wide-certificate-packed-retention.md)

The shared entry and packed control select their continuation at the handoff. The control continuation's `.text` and `.text.unlikely` match PR #164 byte for byte. GCC reports a 30,688-byte shared entry frame, a 368-byte continuation frame, and a 272-byte refresh frame.

## Matched measurements

The paired fixtures use the two predeclared 97/128 warmups, both long-period orders, and both leading-row change patterns. They contain sixteen records each. The measurement covers 61-, 62-, and 63-bit fields with seeds 133–135.

Three serial runs on CPU 2 timed the candidate, the shared-entry packed control, and the independent PR #164 build at `eb052d4` on the same warm files. Each timing observation is the median of 15 rotating groups of 24 decisions. It includes opening the file, hashing, membership checks, framing, reads, and replay. Each pooled field cell contains nine seed and run observations. The host used GCC 14.2.0, CPython 3.12.14, and an Intel Xeon Platinum 8573C. Exact suites ran on other pinned cores.

| Long periods in order | Warmup first period and changed rows | #164, µs | Repartitioned, µs | Throughput ratio vs. #164 |
| ---: | --- | ---: | ---: | ---: |
| 257, 263 | 97, rows 0 and period | 61.042–61.856 | 39.796–40.995 | 1.494–1.539× |
| 257, 263 | 97, rows 0 and period + 3 | 59.993–62.291 | 40.647–41.713 | 1.486–1.514× |
| 257, 263 | 128, rows 0 and period | 61.007–61.843 | 40.266–40.474 | 1.516–1.524× |
| 257, 263 | 128, rows 0 and period + 3 | 61.541–61.706 | 40.437–41.016 | 1.520–1.529× |
| 263, 257 | 97, rows 0 and period | 60.597–60.916 | 40.103–40.462 | 1.514–1.522× |
| 263, 257 | 97, rows 0 and period + 3 | 60.717–61.257 | 39.812–40.611 | 1.504–1.531× |
| 263, 257 | 128, rows 0 and period | 60.897–62.605 | 40.547–40.690 | 1.493–1.526× |
| 263, 257 | 128, rows 0 and period + 3 | 60.778–63.344 | 40.419–41.275 | 1.496–1.545× |

The 24 target cells reached **1.486–1.545×** pooled throughput against #164 and **1.482–1.536×** against the shared-entry control. Each pooled ratio is the median of paired baseline-to-candidate timing ratios. The uncapped controls include switching, fixed-period, sparse, dense, unrelated, and unique workloads. Four individual uncapped run medians fell below 0.95× against #164. The lowest was 0.892×.

| Control suite | Field and workload cells | Lowest ratio vs. #164 | Lowest ratio vs. shared-entry control |
| --- | ---: | ---: | ---: |
| All uncapped controls | 231 | 0.961× | 0.971× |
| 12,378-byte cap | 12 | 0.997× | 0.989× |
| 18,558-byte cap | 12 | 0.982× | 0.990× |
| Period 173 | 12 | 0.993× | 0.990× |
| Period 255 | 12 | 0.994× | 0.989× |
| Period 256 | 12 | 0.994× | 0.988× |
| One long retained period | 24 | 0.984× | 0.983× |

## Exact checks

The affine oracle and UBSan checks cover complete and short records, invalid sums inside and after the proposed seed, and truncated headers and bodies. The instrumented build compared the unread bytes before and after compacting both partial headers and partial bodies. It also checked the overlapping kept block and compared all staging bytes, cursors, and retained metadata on rejection. A short record with period 263 beside period 262 produced a capacity rejection when its complete seed and unread suffix exceeded the proposed input span. A failed proposal followed by another candidate within the same refill consumed only one discovery attempt. Full and truncated streams through a pipe with 4,079-byte writes agreed with affine replay. All 53 repository Python unit tests passed.

The follow-up will measure packed retention on capped reads and preserve the same input and slot invariants during the capped handoff.

## Reproduction

The bundled benchmark reports the last two readers in `packed_window_period_us` and `repartitioned_window_period_us`. Repeat the cap commands three times, then pool paired sample ratios across seeds and runs. For the independent baseline, compile the last reader from `eb052d4` with the same `compile_checks` flags and time it alongside these two readers.

```sh
for cap in 0 12378 18558; do
  taskset -c 2 python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py --read-ahead --timing-chunk-cap "$cap"
done
for cap in 0 12378 18558; do
  python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py --read-ahead --sanitize --checks-only --timing-chunk-cap "$cap"
done
```
