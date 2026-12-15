# Retaining both long periods on capped reads

The capped reader can now retain the independently proved 257-row and 263-row periods in a single stream. The pair takes 6,240 bytes and moves the input boundary by 96 bytes inside the 24,720-byte staging array.

## Capped handoff

The split-window reader continues to prove and retain its smaller slots as before. When a record misses the retained slots, the new path can try a long-period proposal once per refill. It starts beyond four leading rows and checks at most seven candidate distances from 257 to 263. The matching prefix proposes a period for the shared exact proof.

The first long proposal must pass the complete seed and record checks. On success, the capped path hands the current input window, most recently matched verified block, and newly proved block to the retained loop. In-window references end at that handoff. The retained loop receives the refill index at which discovery already ran, so it cannot spend a second attempt on the same refill. A rejected proposal leaves the input and prior slots intact and returns to the ordinary split-window path.

In the traced 61-bit offset fixtures, the 12,378-byte cap admitted the second long proof on record 12. At the 18,558-byte cap, that record shared the handoff refill and the second proof ran on record 14.

The retained loop uses the same buffer boundary proof as PR #165. Each pull asks for at most the lesser of the remaining input capacity and the caller's read cap. The 18,558-byte fixture can compact unread data while the 12,378-byte fixture often has space for the boundary change with its cursors intact. The shared proof protects both the retained seed and all unread bytes before publishing the placement. [Repartition proof](wide-certificate-repartitioned-retention.md)

The independent baseline was built from `0e501d6`. The in-process control shares the split-window entry with the capped reader. GCC reports a 30,624-byte entry frame and a 592-byte capped continuation frame, with the same 24,720-byte staging array.

## Matched measurements

The target contains 16 records in each of the eight paired-period fixtures from PR #165, across 61-, 62-, and 63-bit fields at both caps. Three serial runs on CPU 2 interleaved the candidate with the shared-entry control and the separate PR #165 build on identical warm files. Each observation is the median of 15 rotating groups of 24 decisions and includes opening the file, hashing, membership checks, framing, reads, and replay. A pooled cell contains nine observations across seeds 133–135 and the three runs, and its throughput ratio is the median of the paired ratios. The host used GCC 14.2.0, CPython 3.12.14, and an Intel Xeon Platinum 8573C. The exact suites ran on other pinned cores.

| Read cap | Long periods in order | Warmup first period and changed rows | #165, µs | Capped long retention, µs | Throughput ratio vs. #165 |
| ---: | --- | --- | ---: | ---: | ---: |
| 12,378 | 257, 263 | 97, rows 0 and period | 75.181–76.959 | 37.968–38.681 | 1.950–1.969× |
| 12,378 | 257, 263 | 97, rows 0 and period + 3 | 75.535–76.833 | 38.623–39.098 | 1.940–1.986× |
| 12,378 | 257, 263 | 128, rows 0 and period | 73.486–76.081 | 38.693–39.278 | 1.890–1.952× |
| 12,378 | 257, 263 | 128, rows 0 and period + 3 | 73.908–75.671 | 38.688–39.254 | 1.910–1.931× |
| 12,378 | 263, 257 | 97, rows 0 and period | 74.641–77.293 | 38.101–39.134 | 1.958–1.976× |
| 12,378 | 263, 257 | 97, rows 0 and period + 3 | 75.300–76.906 | 38.390–38.912 | 1.929–1.972× |
| 12,378 | 263, 257 | 128, rows 0 and period | 73.777–74.709 | 38.710–39.194 | 1.867–1.919× |
| 12,378 | 263, 257 | 128, rows 0 and period + 3 | 74.154–75.955 | 38.481–39.206 | 1.893–1.941× |
| 18,558 | 257, 263 | 97, rows 0 and period | 71.505–71.759 | 43.282–43.873 | 1.615–1.647× |
| 18,558 | 257, 263 | 97, rows 0 and period + 3 | 71.717–72.243 | 43.429–44.002 | 1.609–1.635× |
| 18,558 | 257, 263 | 128, rows 0 and period | 69.960–72.368 | 43.691–44.105 | 1.578–1.625× |
| 18,558 | 257, 263 | 128, rows 0 and period + 3 | 69.943–71.646 | 43.707–43.952 | 1.600–1.615× |
| 18,558 | 263, 257 | 97, rows 0 and period | 71.523–72.075 | 43.455–43.895 | 1.600–1.643× |
| 18,558 | 263, 257 | 97, rows 0 and period + 3 | 71.764–72.685 | 43.601–43.672 | 1.605–1.646× |
| 18,558 | 263, 257 | 128, rows 0 and period | 70.123–70.490 | 43.586–43.839 | 1.587–1.616× |
| 18,558 | 263, 257 | 128, rows 0 and period + 3 | 70.101–70.765 | 43.222–43.525 | 1.596–1.623× |

All 48 target cells reached **1.578–1.986×** pooled throughput against #165 and **1.579–1.986×** against the shared-entry control. The lowest individual control median against #165 was 0.936×, with three individual control medians below 0.95×.

| Control suite | Field and workload cells | Lowest ratio vs. #165 | Lowest ratio vs. shared-entry control |
| --- | ---: | ---: | ---: |
| Uncapped workloads | 255 | 0.986× | 0.976× |
| 12,378-byte interleaved controls | 12 | 0.984× | 0.980× |
| 18,558-byte interleaved controls | 12 | 0.972× | 0.996× |

## Exact checks

Complete affine and UBSan suites passed at caps 0, 12,378, and 18,558 bytes. The instrumented capped runs observed both retained proofs and later reuse in both period orders at 61–63 bits. They verified the read-size limit, checked the unread bytes and kept slot during overlap, and compared staging, slot metadata, and cursors after a rejected proof or capacity check. A valid record with extra differences exercised ordinary exact fallback after a failed handoff. The short record with period 263 alongside period 262 exercised capacity rejection after activation on the 18,558-byte cap. Compaction preserved partial headers and bodies before the reader correctly rejected the truncated stream. Invalid sums agreed with affine replay. Full and truncated streams written in 4,079-byte pipe chunks did as well. All 53 Python unit tests passed.

The next checkpoint is to prove and retain a first long period when a capped stream starts with no verified smaller slot.

## Reproduction

The comparison columns are `repartitioned_window_period_us` and `capped_long_window_period_us`. The old capped transport enters the shared split-window control. The independent control comes from compiling the last reader from `0e501d6` with the same flags.

```sh
for cap in 0 12378 18558; do
  taskset -c 2 python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py --read-ahead --timing-chunk-cap "$cap"
done
for cap in 0 12378 18558; do
  python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py --read-ahead --sanitize --checks-only --timing-chunk-cap "$cap"
done
```
