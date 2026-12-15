# A moving decisive period window

The moving-witness fixtures retain 16 records, the shared early six-row motif, and distinct long templates with disjoint tails. Both periods match the four-row windows at rows four, twelve, 124, and 245. Row 186 supports only the true period. The valid changes at row zero and either `period + 217` or `period + 219` leave row 217 supporting only the rival.

The two later comparisons at rows 202 and 171 both tie. Among rows 136, 148, and 160, only one compares differently for the two periods. The series `scan136`, `scan148`, and `scan160` keep the respective true-period comparison and copy the other two exact windows to the positions reached by the rival, giving two ties and one true-only match. The windows start 12, 24, and 36 rows after the original middle probe.

## Baseline and acceptance criteria

Build the verifier and bindings from PR #181 at `466a459` separately. Check the claimed recurrence geometry for every record, then measure every cell and compare complete, short, invalid, and truncated streams with affine replay and UBSan.

The 108 target cells cross three decisive locations, both template orders, both changed-row patterns, 61–63-bit fields, and the uncapped, 12,378-byte, and 18,558-byte read modes. Use seeds 133–135. Require at least 1.25× pooled throughput in every target and at least 95% of baseline throughput on every prior control. Test a scan bounded to the three windows only when the existing comparisons leave two nominations unresolved. Preserve complete seed and record verification, one proof attempt per actual refill, and the 24,720-byte staging array.

## Independent baseline

Built PR #181's verifier and bindings separately using GCC 14.2.0, read-ahead, the segment row policy, reciprocal arithmetic, point membership, exceptional-case reciprocals, and tangent caching. Timed warm files on CPU 2. Each seed observation is the median of 15 groups of eight decisions. The table gives seed ranges in microseconds per 16-record stream.

| Decisive row | First period | Changed-row pattern | Bits | Uncapped | 12,378 bytes | 18,558 bytes |
| ---: | ---: | --- | ---: | ---: | ---: | ---: |
| 136 | 257 | start | 61 | 58.151–60.063 | 70.217–71.773 | 69.341–77.725 |
| 136 | 257 | start | 62 | 59.684–64.501 | 70.613–74.012 | 68.687–68.874 |
| 136 | 257 | start | 63 | 59.651–66.091 | 73.258–76.936 | 69.387–71.927 |
| 136 | 257 | offset | 61 | 59.548–62.708 | 71.002–79.532 | 68.715–69.756 |
| 136 | 257 | offset | 62 | 59.447–60.180 | 70.723–72.785 | 69.834–71.425 |
| 136 | 257 | offset | 63 | 59.641–62.003 | 70.230–74.881 | 69.103–70.268 |
| 136 | 263 | start | 61 | 58.102–62.575 | 70.864–72.045 | 69.511–71.759 |
| 136 | 263 | start | 62 | 59.678–62.209 | 70.604–77.763 | 68.593–70.516 |
| 136 | 263 | start | 63 | 59.726–62.512 | 72.229–73.125 | 70.230–71.836 |
| 136 | 263 | offset | 61 | 58.188–61.347 | 69.958–71.031 | 69.061–69.483 |
| 136 | 263 | offset | 62 | 57.502–65.458 | 71.395–74.168 | 69.144–71.964 |
| 136 | 263 | offset | 63 | 57.564–60.075 | 71.012–77.602 | 70.284–78.183 |
| 148 | 257 | start | 61 | 57.229–62.174 | 71.693–77.807 | 69.321–74.404 |
| 148 | 257 | start | 62 | 58.323–67.195 | 71.203–75.307 | 71.186–73.044 |
| 148 | 257 | start | 63 | 60.299–65.022 | 72.316–73.603 | 68.936–71.736 |
| 148 | 257 | offset | 61 | 59.663–62.896 | 70.650–75.487 | 69.717–77.626 |
| 148 | 257 | offset | 62 | 57.532–59.555 | 71.839–74.455 | 69.466–72.360 |
| 148 | 257 | offset | 63 | 59.314–61.883 | 70.756–72.711 | 69.190–79.053 |
| 148 | 263 | start | 61 | 59.394–60.234 | 68.771–76.623 | 67.416–73.138 |
| 148 | 263 | start | 62 | 57.323–61.219 | 70.604–72.894 | 68.751–71.751 |
| 148 | 263 | start | 63 | 59.737–63.038 | 68.771–72.153 | 68.978–71.094 |
| 148 | 263 | offset | 61 | 57.389–60.088 | 70.498–72.732 | 70.649–72.589 |
| 148 | 263 | offset | 62 | 59.441–61.631 | 70.309–72.199 | 69.937–71.094 |
| 148 | 263 | offset | 63 | 57.589–59.057 | 72.906–75.056 | 68.257–72.484 |
| 160 | 257 | start | 61 | 59.535–62.315 | 70.704–72.142 | 68.727–73.314 |
| 160 | 257 | start | 62 | 59.586–60.763 | 69.870–72.979 | 68.193–71.291 |
| 160 | 257 | start | 63 | 59.660–65.024 | 69.475–71.413 | 68.849–72.419 |
| 160 | 257 | offset | 61 | 59.667–60.260 | 70.721–71.830 | 69.406–72.757 |
| 160 | 257 | offset | 62 | 59.731–76.531 | 69.720–82.678 | 70.049–75.657 |
| 160 | 257 | offset | 63 | 60.059–67.388 | 73.060–74.292 | 69.770–70.454 |
| 160 | 263 | start | 61 | 59.403–60.927 | 69.270–71.445 | 68.719–75.768 |
| 160 | 263 | start | 62 | 58.268–62.199 | 71.996–75.070 | 70.624–76.773 |
| 160 | 263 | start | 63 | 59.072–61.257 | 71.442–79.637 | 69.156–69.275 |
| 160 | 263 | offset | 61 | 59.648–62.455 | 70.437–75.021 | 70.919–71.568 |
| 160 | 263 | offset | 62 | 62.635–63.136 | 69.473–76.121 | 70.362–74.300 |
| 160 | 263 | offset | 63 | 57.799–60.575 | 68.241–75.706 | 68.965–74.823 |

The 108 cell medians ranged from 57.632 to 77.201 µs. Every record matched the declared window geometry and changed-row offsets, and the template tails were disjoint across all three fields and seeds. The separate UBSan build agreed with affine replay for every cap on complete valid streams, a short valid first record, an invalid sum in the decisive window, a partial header, and a partial body.

## Matched verification results

Each observation alternated the two readers within 15 groups of 24 decisions. The builds used the same flags, fixtures, warm files, and CPU within a pass. Fresh processes varied library load order across passes. Passes a, b, and c ran on CPU 2. Passes d and e ran on CPU 1 after the uncapped exact suite finished. The five-vCPU host had a four-CPU cgroup budget. The two capped exact suites shared one core while both timing series were active, and the capped suites returned to separate cores after pass c. The pooled ratio is the median of 15 paired baseline-to-candidate ratios across three seeds and 5 passes. Timing includes opening the file, hashing, membership, reads, framing, and replay. GCC 14.2.0 and Python 3.12.14 ran on an x86-64 KVM guest with an Intel Xeon Platinum 8573C.

Use the final reader returned by `compile_checks` with the same flags as the independent baseline. Build the verifier and bindings from `466a459` separately and use this branch's fixtures for both builds. At the capped settings the prior controls are the interleaved and paired schedules, cold and same-period templates, and the crowded-anchor, repeated-row, pair, six-row, neighbor, later-separator, overlapping-period, tied-later-window, masked-witness, misleading-first-witness, misleading-later-witness, and unresolved-third-window cases. The uncapped grid uses all earlier workloads.

| Read mode | Decisive row | First period | Changed-row pattern | #181, µs | Bounded scan, µs | Throughput ratio |
| --- | --- | ---: | --- | ---: | ---: | ---: |
| Uncapped | 136 | 257 | start | 62.856–110.337 | 28.560–45.134 | 2.302–2.419× |
| Uncapped | 136 | 257 | offset | 63.126–111.092 | 28.471–44.719 | 2.283–2.432× |
| Uncapped | 136 | 263 | start | 63.571–109.754 | 28.654–45.108 | 2.279–2.421× |
| Uncapped | 136 | 263 | offset | 62.595–110.669 | 27.769–43.993 | 2.312–2.480× |
| Uncapped | 148 | 257 | start | 63.192–110.691 | 28.155–44.092 | 2.301–2.467× |
| Uncapped | 148 | 257 | offset | 62.537–111.723 | 28.566–44.882 | 2.269–2.447× |
| Uncapped | 148 | 263 | start | 62.906–110.616 | 29.069–44.454 | 2.271–2.469× |
| Uncapped | 148 | 263 | offset | 62.472–110.567 | 27.741–44.197 | 2.314–2.467× |
| Uncapped | 160 | 257 | start | 61.917–111.196 | 27.580–43.997 | 2.279–2.454× |
| Uncapped | 160 | 257 | offset | 62.289–110.502 | 27.642–44.639 | 2.268–2.423× |
| Uncapped | 160 | 263 | start | 62.518–111.336 | 27.393–44.322 | 2.259–2.474× |
| Uncapped | 160 | 263 | offset | 63.764–110.137 | 28.635–44.232 | 2.273–2.486× |
| 12,378 bytes | 136 | 257 | start | 76.619–126.559 | 23.727–33.749 | 3.313–3.509× |
| 12,378 bytes | 136 | 257 | offset | 75.722–122.721 | 22.816–35.149 | 3.335–3.456× |
| 12,378 bytes | 136 | 263 | start | 74.994–124.165 | 22.731–34.634 | 3.287–3.433× |
| 12,378 bytes | 136 | 263 | offset | 74.278–123.609 | 22.838–34.323 | 3.273–3.537× |
| 12,378 bytes | 148 | 257 | start | 75.206–126.292 | 23.174–35.669 | 3.293–3.520× |
| 12,378 bytes | 148 | 257 | offset | 74.021–127.145 | 22.435–34.735 | 3.297–3.584× |
| 12,378 bytes | 148 | 263 | start | 76.020–127.834 | 23.786–35.751 | 3.222–3.394× |
| 12,378 bytes | 148 | 263 | offset | 73.928–125.016 | 23.064–34.983 | 3.214–3.498× |
| 12,378 bytes | 160 | 257 | start | 74.682–123.722 | 23.344–35.329 | 3.293–3.540× |
| 12,378 bytes | 160 | 257 | offset | 75.108–125.515 | 22.658–35.195 | 3.337–3.514× |
| 12,378 bytes | 160 | 263 | start | 74.302–124.208 | 22.790–34.586 | 3.311–3.456× |
| 12,378 bytes | 160 | 263 | offset | 73.548–125.012 | 23.300–34.757 | 3.199–3.470× |
| 18,558 bytes | 136 | 257 | start | 118.377–119.811 | 35.017–35.571 | 3.293–3.386× |
| 18,558 bytes | 136 | 257 | offset | 118.302–121.036 | 34.245–35.728 | 3.228–3.297× |
| 18,558 bytes | 136 | 263 | start | 117.751–118.967 | 34.497–34.943 | 3.300–3.340× |
| 18,558 bytes | 136 | 263 | offset | 118.763–119.104 | 34.543–35.123 | 3.323–3.416× |
| 18,558 bytes | 148 | 257 | start | 118.525–120.315 | 34.710–35.297 | 3.303–3.403× |
| 18,558 bytes | 148 | 257 | offset | 118.289–121.241 | 34.559–35.249 | 3.278–3.404× |
| 18,558 bytes | 148 | 263 | start | 117.550–121.311 | 34.824–34.878 | 3.279–3.415× |
| 18,558 bytes | 148 | 263 | offset | 118.835–119.683 | 34.768–35.060 | 3.294–3.363× |
| 18,558 bytes | 160 | 257 | start | 118.780–120.571 | 35.033–35.547 | 3.275–3.390× |
| 18,558 bytes | 160 | 257 | offset | 117.466–121.024 | 34.776–35.349 | 3.327–3.367× |
| 18,558 bytes | 160 | 263 | start | 118.832–119.838 | 34.487–34.885 | 3.285–3.367× |
| 18,558 bytes | 160 | 263 | offset | 118.361–120.966 | 34.760–34.903 | 3.357–3.393× |

All 108 target cells reached **2.259–3.584×** pooled throughput. The lowest pooled control was 0.972×. The lowest individual control median was 0.920×. Of 4,515 individual control medians, 45 fell below 0.95×.

| Read mode | Prior control cells | Lowest pooled ratio vs. #181 |
| --- | ---: | ---: |
| Uncapped | 447 | 0.975× |
| 12,378 bytes | 228 | 0.978× |
| 18,558 bytes | 228 | 0.972× |

## Bounded exact scan

The scan runs only after two unique nominations disagree and both the third and fourth comparisons match both periods or neither period. Its three four-row windows are 12, 24, and 36 rows after the original middle probe. The scan is skipped unless all three windows fit before the fourth window. It makes at most six direct comparisons with the same two nominated periods.

A window matching both periods or neither gives no exclusive support. Unopposed support for the first nomination replaces the later choice. Exclusive support for the later nomination keeps the prior choice and can end the scan immediately. Absent, tied, or conflicting scan evidence therefore keeps the prior choice.

Instrumented UBSan replay checked all three decisive locations, empty and tied evidence, conflicting evidence in both scan orders, and a misleading exclusive match. It confirmed one complete proof attempt per actual refill, both retained templates, overlap, and the original 24,720-byte staging array. A rejected proof preserved unread and retained bytes and cursors. Actual short and partial pipe reads agreed with affine replay.

All 648 sampled prior streams matched the baseline proof, staging, and first four window counters, and did not enter the scan. The matched libraries had byte-identical ordinary `.text` and the same verifier entry address. All three full affine and UBSan suites and 53 unit tests passed. Reproduce the suites with `--read-ahead --sanitize --checks-only --timing-chunk-cap CAP` at each cap.

## Next checkpoint

Rotate a valid changed row through the three scanned windows so that one window exclusively favors the rival and two exclusively favor the true period. Compare exact tallying within the same three-window budget against this revision, preserving the full proof regardless of the result.
