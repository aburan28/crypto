# Bootstrapping long-period retention on uncapped reads

The uncapped reader can bootstrap on the cold 257/263 fixtures while keeping the 24,720-byte staging array. It waits for enough consumed space to keep a verified seed and all unread bytes inside the 18,576-byte input span before reserving the rest for retained proofs.

## Admission and handoff

The admission check uses the largest distance the bounded scan can propose for the current row count. It checks occupancy before reading an anchor and spends no discovery attempt when that upper bound cannot fit. For a full-length row body, this reserves 72 bytes more than period 257 needs. The bound makes the pre-discovery check independent of the actual period.

For a regular file that fills the first read, the first 6,180-byte record leaves 18,540 unread bytes. A 257-row or 263-row seed would bring the combined length to 21,624 or 21,696 bytes. The second record leaves 12,360 unread bytes, and either seed then fits. The second record can use the first discovery attempt of that same refill. A shorter read may leave room to prove the first record immediately.

The shared continuation verifies the complete seed and record before writing staged data. On acceptance it moves the consumed seed to the front, compacts the unread suffix with overlap-safe movement, and installs the seed in the reserve. The earlier in-window references end at the handoff. The retained loop starts with the same refill index, whose discovery attempt has already been spent. Failed proposals preserve the staging bytes, input cursors, and retained slots. Capped requests use the prior capped bootstrap path. [Capped bootstrap proof](wide-certificate-capped-bootstrap.md) · [Overlap-safe repartition](wide-certificate-repartitioned-retention.md)

Both uncapped readers share the full-window entry before handoff. GCC reports a 30,688-byte full-window frame and a 576-byte long continuation frame, with one 24,720-byte staging array.

## Matched measurements

The twelve uncapped targets reuse the predeclared 16-record cold streams from PR #167. They cover both long-period orders, both leading-row changes, and 61-, 62-, and 63-bit fields. The capped controls include cold, warm, and interleaved fixtures at both earlier read widths.

Three serial runs on CPU 2 interleaved the new reader, the shared-entry control, and a separate PR #167 build at `2ce3390` on the same warm input files. Each observation is the median of 15 rotating groups of 24 decisions and includes opening the file, hashing, membership checks, framing, reads, and replay. A pooled cell contains nine paired observations over seeds 133–135 and the three runs. The host used GCC 14.2.0, CPython 3.12.14, and an Intel Xeon Platinum 8573C. The exact suites ran on other pinned cores.

| Long periods in order | Changed rows | #167, µs | Bootstrap, µs | Throughput ratio vs. #167 |
| --- | --- | ---: | ---: | ---: |
| 257, 263 | 0 and period | 102.143–104.065 | 46.092–47.464 | 2.165–2.230× |
| 257, 263 | 0 and period + 3 | 102.124–103.298 | 46.536–47.516 | 2.200–2.250× |
| 263, 257 | 0 and period | 102.519–103.855 | 46.493–47.005 | 2.212–2.243× |
| 263, 257 | 0 and period + 3 | 100.217–102.588 | 46.098–46.207 | 2.194–2.231× |

All 12 target cells reached **2.165–2.250×** pooled throughput against #167 and **2.153–2.235×** against the shared-entry control. The lowest individual control median against #167 was 0.929×, with six individual control medians below 0.95×.

| Control suite | Field and workload cells | Lowest ratio vs. #167 | Lowest ratio vs. shared-entry control |
| --- | ---: | ---: | ---: |
| Uncapped controls | 255 | 0.972× | 0.966× |
| 12,378-byte capped controls | 48 | 0.968× | 0.967× |
| 18,558-byte capped controls | 48 | 0.981× | 0.975× |

## Exact checks

The affine and UBSan suites covered complete and shortened first records, invalid sums, valid exact fallback, and incomplete headers and bodies. The instrumented proof observed occupancy deferral followed by slot installation in the same refill. After a rejected eligible proof it compared the full staging array, cursors, refill index, and retained metadata. A valid record that exceeded the reuse proof's difference budget then took ordinary exact replay, with later discovery confined to the next refill.

The probe compared unread bytes during overlapping compaction, checked the overlapping kept block on the second proof, and observed later reuse of both periods. Tests preserved partial headers and bodies before rejecting the truncated streams. Complete and truncated streams written through pipes in 4,079-byte chunks agreed with affine replay. All 53 Python tests passed.

The next checkpoint will measure two distinct verified templates that share the same long period.

## Reproduction

The bundled comparison columns are `bootstrapped_long_window_period_us` and `full_bootstrap_period_us`. For the independent baseline, compile the last reader from `2ce3390` with the same flags and time it alongside the bundled readers.

```sh
for cap in 0 12378 18558; do
  taskset -c 2 python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py --read-ahead --timing-chunk-cap "$cap"
done
for cap in 0 12378 18558; do
  python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py --read-ahead --sanitize --checks-only --timing-chunk-cap "$cap"
done
```
