# Bootstrapping long-period retention on capped reads

The capped bootstrap reader starts with an empty reserve. It can prove period 257 or 263 on the first eligible record, then keep both periods when the other one is proved. The two blocks occupy 6,240 bytes of the 24,720-byte staging array.

## Empty first slot

The split-window entry keeps one discovery attempt per refill. In bootstrap mode it can check the seven anchored distances from 257 to 263 even when the reserve is empty. The existing warm mode still requires a proved smaller slot. Both modes use the same exact seed and complete-record proof before a handoff.

An empty slot contributes zero retained bytes. The helper computes a reserve offset only for a present block, so an empty slot needs no address. Before installing the first long block, the verifier checks the complete seed and verifies the record against the seed, including each difference. Rejected proposals preserve the staging bytes, cursors, and retained slots. A valid record that exceeds the reuse proof's difference budget continues through ordinary exact replay.

After a successful proof, the retained loop starts with the caller's read cap and the refill index whose discovery attempt was spent. When the other long period is proved, the reader moves the input boundary by 96 bytes and uses the existing overlap-safe compaction and placement. The default entry and both capped modes share the split-window loop before handoff. GCC reports a 30,624-byte split-window frame and a 576-byte capped continuation frame, with one 24,720-byte staging array. [Prior capped handoff](wide-certificate-capped-long-retention.md) · [Placement proof](wide-certificate-repartitioned-retention.md)

## Matched measurements

Each cold stream starts with two groups of three records of period A followed by one of period B, then alternates A and B for the last eight records. The targets cover both period orders and both leading-row patterns at caps of 12,378 and 18,558 bytes and fields of 61, 62, and 63 bits.

Three serial runs on CPU 2 interleaved the bootstrap reader, the shared-entry warm reader, and a separate PR #166 build at `7a801b8` against the same warm files. Each observation is the median of 15 rotating groups of 24 decisions. It includes opening the file, hashing, membership checks, framing, reads, and replay. Each pooled cell contains nine observations from seeds 133–135 and the three runs. The host used GCC 14.2.0, CPython 3.12.14, and an Intel Xeon Platinum 8573C. The exact suites ran on other pinned cores.

| Read cap | Long periods in order | Changed rows | #166, µs | Bootstrap, µs | Throughput ratio vs. #166 |
| ---: | --- | --- | ---: | ---: | ---: |
| 12,378 | 257, 263 | 0 and period | 105.110–105.685 | 35.201–35.830 | 2.930–2.995× |
| 12,378 | 257, 263 | 0 and period + 3 | 104.191–105.093 | 35.895–36.851 | 2.875–2.950× |
| 12,378 | 263, 257 | 0 and period | 104.549–105.452 | 35.020–35.221 | 2.939–2.999× |
| 12,378 | 263, 257 | 0 and period + 3 | 104.909–105.761 | 35.448–36.320 | 2.924–2.953× |
| 18,558 | 257, 263 | 0 and period | 102.287–104.467 | 35.203–36.164 | 2.832–2.931× |
| 18,558 | 257, 263 | 0 and period + 3 | 103.516–103.944 | 35.410–35.660 | 2.888–2.906× |
| 18,558 | 263, 257 | 0 and period | 101.634–104.345 | 35.319–35.735 | 2.825–2.919× |
| 18,558 | 263, 257 | 0 and period + 3 | 102.179–105.326 | 34.762–35.622 | 2.857–2.951× |

All 24 target cells reached **2.825–2.999×** pooled throughput against #166 and **2.842–2.979×** against the shared-entry control. The lowest individual control median against #166 was 0.932×, with four individual control medians below 0.95×.

| Control suite | Field and workload cells | Lowest ratio vs. #166 | Lowest ratio vs. shared-entry control |
| --- | ---: | ---: | ---: |
| Uncapped workloads | 267 | 0.968× | 0.965× |
| 12,378-byte warm and interleaved controls | 36 | 0.988× | 0.983× |
| 18,558-byte warm and interleaved controls | 36 | 0.993× | 0.980× |

## Exact checks

The affine and UBSan suites covered complete and short first records, invalid sums inside and after the proposed seed, valid ordinary fallback after a failed reuse proof, and partial headers and bodies. An instrumented run compared the entire staging array, cursors, and slot metadata when an empty-reserve proof failed. It confirmed that a successful first proof installs exactly one slot, the second proof preserves the overlapping kept block, and later records replay both long periods. The probe checked every read request against its cap and checked at most one discovery attempt per refill.

At the 18,558-byte cap, directed truncations left either part of a header or part of a body staged during compaction. The probe checked that the unread bytes survived the move and the verifier rejected the truncated stream. Complete and truncated pipe streams sent in 4,079-byte writes agreed with affine replay. All 53 Python unit tests passed.

The next checkpoint is to bootstrap from uncapped full read-ahead by deferring a proposal until the verified seed and unread bytes fit the reserved layout.

## Reproduction

The bundled benchmark reports the warm and bootstrap readers in `capped_long_window_period_us` and `bootstrapped_long_window_period_us`. For the independent control, compile the last reader from `7a801b8` with the same flags and time it alongside the two bundled readers.

```sh
for cap in 0 12378 18558; do
  taskset -c 2 python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py --read-ahead --timing-chunk-cap "$cap"
done
for cap in 0 12378 18558; do
  python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py --read-ahead --sanitize --checks-only --timing-chunk-cap "$cap"
done
```
