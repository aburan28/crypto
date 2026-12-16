# Exact retention when all extended votes disappear

Use 16-record streams with disjoint template tails at periods 257 and 263. The two templates share the leading six-row motif. The earlier comparisons at rows 4, 12, 124, 171, 202, and 245 tie. Row 186 favors the true period and row 217 favors the rival.

Start with the short-window geometry of the `wide` series. At the clean location, the true period alone matches through four rows. At the other two locations, only the rival matches through four rows and both rival matches fail at eight. Restore row zero of the first period and place that row's valid change at the fifth row of the clean window in the second period. The true match still holds for four rows and now fails at eight. That edit lands at clean row minus two or plus ten in the rival overlap. The 12-row spacing keeps the edit outside every rival eight-row voting window. For the last clean location, its latest rival-relative position is 170.

The true period must have exactly four complete-overlap differences. The rival must have more than four. The overlap limit derives from the aligned seed proof in PR #186. If the filter selects a nominee, verify the full seed and every changed row.

## Baseline and acceptance criteria

Capture a separate PR #186 build before changing the verifier. Check all 16 records in every scheduled stream at seeds 133–135. The 108 performance cells cross clean locations 136, 148, and 160, the two first-template orders, the two changed-row patterns, 61–63-bit fields, and uncapped, 12,378-byte, and 18,558-byte reads.

Require at least 1.25× pooled throughput on every target and at least 95% of prior throughput on every pooled control. Reuse the overlap filter after an empty eight-row vote. Keep the existing choice when both nominees or neither nominee fits. Preserve one complete proof per actual refill and the 24,720-byte staging array. Use affine replay and UBSan for tied filters, five-mismatch fallbacks, invalid changed rows, shorter recurrences, rejected hints, overlapping unread bytes, and partial reads.

## Independent baseline

Built PR #186 at `5f7def5` separately with GCC 14.2.0 and the same final read-ahead reader, segment row policy, reciprocal arithmetic, point membership, exceptional-case reciprocals, and tangent caching. Timed warm files on CPU 2. Each seed observation is the median of 15 groups of eight decisions. The table reports seed ranges in microseconds per 16-record stream.

| Clean row | First period | Changed-row pattern | Bits | Uncapped | 12,378 bytes | 18,558 bytes |
| ---: | ---: | --- | ---: | ---: | ---: | ---: |
| 136 | 257 | offset | 61 | 47.515–60.324 | 52.835–57.142 | 49.977–61.844 |
| 136 | 257 | offset | 62 | 47.945–49.380 | 51.673–53.039 | 50.481–50.918 |
| 136 | 257 | offset | 63 | 47.760–56.340 | 52.938–55.985 | 49.970–50.867 |
| 136 | 257 | start | 61 | 47.350–54.236 | 50.745–60.523 | 48.385–62.421 |
| 136 | 257 | start | 62 | 47.876–48.466 | 50.550–53.625 | 49.047–51.259 |
| 136 | 257 | start | 63 | 48.270–51.400 | 51.958–58.834 | 49.150–51.606 |
| 136 | 263 | offset | 61 | 47.934–48.460 | 53.156–54.607 | 51.303–51.394 |
| 136 | 263 | offset | 62 | 48.081–50.596 | 53.045–54.273 | 49.038–54.535 |
| 136 | 263 | offset | 63 | 45.710–48.523 | 51.673–54.850 | 50.443–51.687 |
| 136 | 263 | start | 61 | 46.096–47.478 | 51.151–56.271 | 49.754–50.877 |
| 136 | 263 | start | 62 | 45.462–51.744 | 52.247–58.305 | 50.010–51.938 |
| 136 | 263 | start | 63 | 47.670–49.853 | 55.008–57.263 | 51.267–61.480 |
| 148 | 257 | offset | 61 | 47.522–50.060 | 52.930–55.094 | 51.721–54.635 |
| 148 | 257 | offset | 62 | 45.229–51.148 | 52.467–53.633 | 49.796–53.075 |
| 148 | 257 | offset | 63 | 45.636–49.255 | 52.624–55.582 | 50.346–52.678 |
| 148 | 257 | start | 61 | 47.001–49.158 | 52.961–56.173 | 49.829–53.110 |
| 148 | 257 | start | 62 | 47.053–48.200 | 50.442–54.170 | 49.381–51.054 |
| 148 | 257 | start | 63 | 45.733–47.251 | 53.132–54.027 | 49.621–53.834 |
| 148 | 263 | offset | 61 | 47.061–48.393 | 53.502–58.949 | 49.578–50.961 |
| 148 | 263 | offset | 62 | 46.445–48.337 | 52.951–53.974 | 50.706–51.739 |
| 148 | 263 | offset | 63 | 46.133–49.514 | 51.890–54.715 | 50.515–54.962 |
| 148 | 263 | start | 61 | 47.891–49.013 | 52.654–57.545 | 49.723–52.634 |
| 148 | 263 | start | 62 | 45.374–50.537 | 52.714–56.007 | 49.885–54.027 |
| 148 | 263 | start | 63 | 45.698–48.834 | 51.035–55.815 | 49.801–51.568 |
| 160 | 257 | offset | 61 | 45.849–50.284 | 52.761–54.987 | 50.544–52.221 |
| 160 | 257 | offset | 62 | 46.772–47.794 | 49.928–53.367 | 49.449–50.894 |
| 160 | 257 | offset | 63 | 49.326–58.364 | 52.432–54.326 | 52.006–57.262 |
| 160 | 257 | start | 61 | 49.053–49.155 | 51.280–54.630 | 51.494–52.048 |
| 160 | 257 | start | 62 | 46.638–48.465 | 50.119–56.101 | 49.425–54.436 |
| 160 | 257 | start | 63 | 47.840–50.614 | 52.154–55.229 | 50.379–53.722 |
| 160 | 263 | offset | 61 | 47.536–50.315 | 52.803–61.816 | 48.770–54.600 |
| 160 | 263 | offset | 62 | 48.032–49.672 | 53.071–57.408 | 49.474–50.199 |
| 160 | 263 | offset | 63 | 45.813–50.019 | 53.509–55.755 | 49.054–51.983 |
| 160 | 263 | start | 61 | 48.542–53.598 | 53.395–54.352 | 49.343–55.044 |
| 160 | 263 | start | 62 | 47.739–48.281 | 52.550–53.973 | 48.273–54.387 |
| 160 | 263 | start | 63 | 49.398–52.968 | 52.770–57.772 | 48.373–61.117 |

The 108 cell medians ranged from 45.375 to 55.903 µs. All 1,728 records met the declared earlier windows, short votes, empty eight-row vote, and complete-overlap bounds. An independent UBSan build agreed with affine replay at all three read modes on complete valid streams, a short valid first record, an invalid sum in the fifth row of the clean window, a partial header, and a partial body. The instrumented PR #186 build chose the rival in all 432 initial and retained-seed nomination probes.

## Matched verification results

Each observation alternated the two readers within 15 groups of 24 decisions. The builds used the same flags, fixtures, warm files, and CPU within a pass. Encoded fixtures were reused across read modes in each pass. Fresh processes varied library load order across passes. Passes a, b, and c ran on CPU 2. Passes d and e ran on CPU 1 after the instrumented checks finished. The five-vCPU host had a four-CPU cgroup budget. The capped exact suites and the earlier-path comparison initially shared CPU 3. The 18,558-byte exact suite moved to CPU 0 after the uncapped exact suite finished. The pooled ratio is the median of 15 paired baseline-to-candidate ratios across three seeds and 5 passes. Timing includes opening the file, hashing, membership, reads, framing, and replay. GCC 14.2.0 and Python 3.12.14 ran on an x86-64 KVM guest with an Intel Xeon Platinum 8573C.

Use the final reader returned by `compile_checks` with the same flags as the independent baseline. Build the verifier and bindings from `5f7def5` separately and use this branch's fixtures for both builds. At the capped settings the prior controls are the interleaved and paired schedules, cold and same-period templates, and the crowded-anchor, repeated-row, pair, six-row, neighbor, later-separator, overlapping-period, tied-later-window, masked-witness, misleading-first-witness, misleading-later-witness, unresolved-third-window, moving-witness, misleading-scan, short-window-majority, tied-eight-row, and tied-ten-row cases. The uncapped grid uses all earlier workloads.

| Read mode | Clean row | First period | Changed-row pattern | #186, µs | Bounded overlap filter, µs | Throughput ratio |
| --- | --- | ---: | --- | ---: | ---: | ---: |
| Uncapped | 136 | 257 | start | 85.699–87.487 | 44.145–44.463 | 1.927–1.989× |
| Uncapped | 136 | 257 | offset | 86.608–88.769 | 44.178–44.829 | 1.941–1.955× |
| Uncapped | 136 | 263 | start | 85.920–86.531 | 44.109–44.593 | 1.925–1.948× |
| Uncapped | 136 | 263 | offset | 86.583–87.651 | 44.175–45.103 | 1.924–1.945× |
| Uncapped | 148 | 257 | start | 84.763–87.888 | 44.032–45.354 | 1.928–1.951× |
| Uncapped | 148 | 257 | offset | 85.511–87.145 | 44.099–44.411 | 1.919–1.966× |
| Uncapped | 148 | 263 | start | 85.894–87.071 | 44.122–44.416 | 1.926–1.947× |
| Uncapped | 148 | 263 | offset | 86.363–86.678 | 44.299–44.792 | 1.942–1.953× |
| Uncapped | 160 | 257 | start | 84.962–88.364 | 44.028–44.443 | 1.923–1.944× |
| Uncapped | 160 | 257 | offset | 85.594–87.902 | 43.985–44.605 | 1.924–1.951× |
| Uncapped | 160 | 263 | start | 85.920–86.680 | 44.218–44.606 | 1.926–1.942× |
| Uncapped | 160 | 263 | offset | 86.330–87.125 | 44.115–44.793 | 1.923–1.939× |
| 12,378 bytes | 136 | 257 | start | 96.798–98.749 | 37.363–38.112 | 2.545–2.625× |
| 12,378 bytes | 136 | 257 | offset | 97.822–99.027 | 37.489–37.960 | 2.584–2.662× |
| 12,378 bytes | 136 | 263 | start | 97.161–98.444 | 37.090–37.783 | 2.576–2.599× |
| 12,378 bytes | 136 | 263 | offset | 96.807–99.561 | 37.562–37.842 | 2.581–2.588× |
| 12,378 bytes | 148 | 257 | start | 95.664–99.831 | 37.495–37.823 | 2.578–2.606× |
| 12,378 bytes | 148 | 257 | offset | 97.213–100.534 | 37.433–37.626 | 2.547–2.600× |
| 12,378 bytes | 148 | 263 | start | 96.658–98.245 | 37.323–37.576 | 2.570–2.593× |
| 12,378 bytes | 148 | 263 | offset | 96.680–100.110 | 37.161–37.790 | 2.558–2.652× |
| 12,378 bytes | 160 | 257 | start | 96.338–98.701 | 37.301–38.547 | 2.554–2.601× |
| 12,378 bytes | 160 | 257 | offset | 96.084–99.067 | 37.521–37.590 | 2.561–2.629× |
| 12,378 bytes | 160 | 263 | start | 97.248–97.687 | 37.480–37.911 | 2.571–2.585× |
| 12,378 bytes | 160 | 263 | offset | 97.943–98.478 | 37.336–37.959 | 2.571–2.590× |
| 18,558 bytes | 136 | 257 | start | 90.627–94.539 | 37.763–37.977 | 2.391–2.482× |
| 18,558 bytes | 136 | 257 | offset | 92.127–93.385 | 37.523–38.269 | 2.408–2.430× |
| 18,558 bytes | 136 | 263 | start | 91.515–93.442 | 38.006–38.155 | 2.402–2.422× |
| 18,558 bytes | 136 | 263 | offset | 92.213–92.959 | 37.769–38.287 | 2.413–2.442× |
| 18,558 bytes | 148 | 257 | start | 91.932–93.313 | 37.486–37.840 | 2.413–2.478× |
| 18,558 bytes | 148 | 257 | offset | 91.790–95.410 | 37.834–38.186 | 2.416–2.440× |
| 18,558 bytes | 148 | 263 | start | 92.416–92.955 | 37.660–38.219 | 2.432–2.452× |
| 18,558 bytes | 148 | 263 | offset | 91.650–92.596 | 37.599–37.953 | 2.397–2.437× |
| 18,558 bytes | 160 | 257 | start | 91.112–93.723 | 37.709–38.076 | 2.389–2.466× |
| 18,558 bytes | 160 | 257 | offset | 91.321–95.163 | 38.165–38.400 | 2.376–2.459× |
| 18,558 bytes | 160 | 263 | start | 91.795–93.284 | 37.436–38.338 | 2.427–2.437× |
| 18,558 bytes | 160 | 263 | offset | 91.889–93.268 | 38.098–38.394 | 2.383–2.423× |

All 108 target cells reached **1.919–2.662×** pooled throughput. The lowest pooled control was 0.975×. The lowest individual control median was 0.916×. Of 7,215 individual control medians, 43 fell below 0.95×.

| Read mode | Prior control cells | Lowest pooled ratio vs. #186 | Workload at the minimum |
| --- | ---: | ---: | --- |
| Uncapped | 627 | 0.978× | `fourth97-all-leading-periods-start`, 62 bits |
| 12,378 bytes | 408 | 0.975× | `vote136263-all-leading-periods-offset`, 61 bits |
| 18,558 bytes | 408 | 0.978× | `eight263-all-leading-periods-offset`, 62 bits |

## Selection and proof

The new gate follows a four-row vote of one to two for the later nominee and runs when none of the three exclusive votes extends through eight rows. It uses the four-mismatch test established in PR #186. A single compatible nominee wins. The previous choice applies if both qualify or both exceed the limit. The nonempty eight-row decisions and the ten-row continuation use their existing rules.

The overlap comparison only selects a nominee. The aligned proof verifies the entire seed and replays every differing row. Changing the result in the fifth row of the clean window keeps the exact mismatch count at four and exercises arithmetic rejection after the filter.

## Exact controls and limits

All three full UBSan streaming suites agree with affine replay on valid and invalid streams, shorter recurrences, rejected hints, and partial headers and bodies. The focused cases also use a 37-byte read cap. To reproduce the full suites, run:

```sh
for cap in 0 12378 18558; do
    python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py \
        --read-ahead --sanitize --checks-only --timing-chunk-cap "$cap"
done
```

Both-compatible fixtures assign valid rows to the connected components of the two strides' equality paths. Their omitted edges leave exactly four mismatches per nominee and preserve the empty eight-row vote. Both-incompatible fixtures add a fifth valid difference to the true overlap while preserving the local votes. Instrumentation confirmed the preserved later selection in both cases, verified one full proof per actual refill, checked intact unread bytes during overlapping compaction in the uncapped and 18,558-byte modes, and checked partial pipe reads. Both retained slots are available within the same 24,720-byte staging array. The 2,268 prior schedule, cap, width, and seed combinations preserved every instrumented selector and proof counter.

Performance measurements cover these 512-row synthetic records and read boundaries. The evidence measures exact verifier throughput.

## Next checkpoint

Measure the case where a one-to-one eight-row vote loses both survivors at ten rows. Start with the `span` series and move the leading valid change to row `clean + 8` inside the first period. Preserve the earlier windows and four-overlap-difference bound. Capture a separately built PR #187 baseline before changing the ten-row continuation.
