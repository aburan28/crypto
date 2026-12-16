# Retention after fourth-record period switches

Overlap-safe retention reached **1.254–1.323×** pooled throughput on the late-switch fixtures. The lowest pooled uncapped control ratio was **0.992×**. The input and retained slots share the **24,720-byte** staging allocation.

## Copy order and exactness

The fourth 512-row record in a full input window starts its body at byte 18,576, where the future reserve begins. Its verified period can therefore overlap one of the retained destinations.

The reader first checks that both proved source spans fit in the 24,720-byte window and that each fits a 3,072-byte retained slot. The older period uses the slot at byte 18,576 and the newer period uses the slot at byte 21,648. Their destination spans are disjoint. The planner uses half-open ranges. It can write the older destination first if that span misses the newer source. Otherwise it can write the newer destination first if that span misses the older source. If both writes would touch the other source, it returns to ordinary full-window replay before advancing the cursor or writing either slot.

The reader verifies any staged suffix before copying. Once the full input window is consumed, each `memmove` handles overlap with its own source. The chosen order preserves the unread source until its move completes, and the second move cannot alter the first destination. The same table and field govern subsequent exact replay. The input span shrinks to 18,576 B only after both copies, keeping reads and compaction below the retained destinations. [Uncapped full-window verification](wide-certificate-full-window-retention.md)

The late reader uses a renamed copy of the ordinary #160 entry, with matching executable bytes before linking and a separate continuation symbol for the overlapping case. Capped reads follow the existing split-read path. GCC reports a 30,672-byte entry frame and a 368-byte late continuation frame. Both share the one staging array.

## Matched measurements

The late-switch fixtures have sixteen 512-row records. Each group of four uses periods 97, 97, 97, 128, or reverses the two period values. In every record of period *s*, rows 0 and *s*, or 0 and *s* + 3, differ from the underlying repeated cycle. The benchmark uses 61–63-bit fields and seeds 133–135.

Three serial CPU-2 runs used the same warm file for each reader. Each timing observation used 15 rotating groups of eight decisions from the existing `measure` harness. It includes opening the file, hashing, table membership, framing, reads, and replay. The host used CPython 3.12.14 and GCC 14.2.0 on an Intel Xeon Platinum 8573C. Times are microseconds per sixteen records, with ranges across the three field widths.

| Starting period and changed rows | #160, µs | Ordered copies, µs | Throughput ratio |
| --- | ---: | ---: | ---: |
| 97, rows 0 and period | 24.641–24.975 | 19.444–19.573 | 1.254–1.275× |
| 97, rows 0 and period + 3 | 24.638–24.872 | 19.508–19.602 | 1.261–1.274× |
| 128, rows 0 and period | 25.469–25.786 | 19.643–19.836 | 1.283–1.323× |
| 128, rows 0 and period + 3 | 25.131–25.533 | 19.655–19.953 | 1.266–1.289× |

The uncapped matrix covered 171 workload-and-field cells, including twelve late-switch targets. The lowest independent late-switch median was 1.232×. Two independent uncapped control medians fell below 0.95×, at 0.946× and 0.947×, while the same cells cleared the pooled target. The pooled minima on the capped interleaved suites were 1.002× at 12,378 B and 0.999× at 18,558 B.

## Exact checks

The affine-oracle and UBSan matrices cover acceptances, invalid sums in the late seed and after the first copy, a partial header at refill, shorter valid tails, truncation, and the two split caps. A separate instrumented build checks both safe orders, overlap with a move's own source, touching ranges, conflict rejection without any writes, and out-of-bounds source spans. The probe observed activation with a reserve intersection in all twelve late-switch fixtures. On a nonseekable pipe, short reads agreed with affine verification for both complete and truncated input. All 53 repository unit tests passed.

## Reproduction

```sh
taskset -c 2 python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py --read-ahead
taskset -c 2 python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py --read-ahead --timing-chunk-cap 12378
taskset -c 2 python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py --read-ahead --timing-chunk-cap 18558
python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py --read-ahead --sanitize --checks-only
```
