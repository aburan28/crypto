# Exact retention after shared matches or misses at the later witness

The unique earlier match at row 186 nominates the rival. At the later witness, row 217, both periods either match or miss. Independently, both periods either match or miss the intervening deciding window at row 202. Together the two windows define four fixture families. The true period has four exact overlap differences. The rival has more than four.

## Baseline and acceptance criteria

Verify all 2,304 records and measure the PR #207 baseline before changing selection. The 144 timing cells cover four witness configurations, both orders of periods 257 and 263, both changed-row patterns, 61–63-bit fields, and request caps 0, 12,378, and 18,558. Require 1.25× pooled throughput per target and 0.95× per prior control. Preserve nomination on both overlap ties, the full proof, one proof attempt per refill, both retained slots, and 24,720 staging bytes.

## Baseline observations

All 2,304 records matched the unique earlier rival nomination, both shared outcomes, and exact overlap bounds. Every stream passed affine replay. Comparing distinct records of one template found four, five, and six retained replay differences for zero, one, and two shared misses respectively.

All 576 direct PR #207 probes preserved the earlier rival nomination at the shared later witness without reaching the deciding or four-row scan windows. The independent UBSan build matched affine replay on 2,160 decisions across all three caps.

Build the PR #207 verifier at `8ff45b9` separately using the final reader from `compile_checks` with reciprocal division and membership, exceptional reciprocal checks, tangent caching, segment policy, streaming, and read-ahead. Use seeds 133–135 and this branch's fixtures. Cell medians pool the three seed medians from 15 groups of eight decisions with rotating reader order. Timing used CPU 2, GCC 14.2.0, and Python 3.12.14 on an Intel Xeon Platinum 8573C.

The 144 cell medians ranged from 47.898 to 70.600 µs per 16-record stream.

| Shared outcomes at 217 and 202 | Read cap | First period | Changed-row pattern | 61 bits, µs | 62 bits, µs | 63 bits, µs |
| --- | --- | ---: | --- | ---: | ---: | ---: |
| match, match | Uncapped | 257 | start | 54.681 | 52.558 | 59.952 |
| match, match | Uncapped | 257 | offset | 56.796 | 57.307 | 51.703 |
| match, match | Uncapped | 263 | start | 49.742 | 53.150 | 53.458 |
| match, match | Uncapped | 263 | offset | 58.478 | 55.415 | 56.414 |
| match, match | 12,378 bytes | 257 | start | 62.582 | 54.180 | 63.547 |
| match, match | 12,378 bytes | 257 | offset | 54.691 | 59.522 | 55.184 |
| match, match | 12,378 bytes | 263 | start | 66.720 | 54.656 | 58.932 |
| match, match | 12,378 bytes | 263 | offset | 64.745 | 61.574 | 64.285 |
| match, match | 18,558 bytes | 257 | start | 61.180 | 51.451 | 59.710 |
| match, match | 18,558 bytes | 257 | offset | 53.546 | 54.952 | 57.560 |
| match, match | 18,558 bytes | 263 | start | 60.097 | 51.575 | 56.500 |
| match, match | 18,558 bytes | 263 | offset | 58.915 | 59.071 | 57.160 |
| match, miss | Uncapped | 257 | start | 55.037 | 62.455 | 51.380 |
| match, miss | Uncapped | 257 | offset | 51.218 | 47.953 | 60.148 |
| match, miss | Uncapped | 263 | start | 50.227 | 54.791 | 49.742 |
| match, miss | Uncapped | 263 | offset | 49.436 | 54.347 | 48.030 |
| match, miss | 12,378 bytes | 257 | start | 55.447 | 65.361 | 55.412 |
| match, miss | 12,378 bytes | 257 | offset | 55.432 | 54.907 | 66.930 |
| match, miss | 12,378 bytes | 263 | start | 57.035 | 55.400 | 56.859 |
| match, miss | 12,378 bytes | 263 | offset | 53.557 | 55.635 | 55.433 |
| match, miss | 18,558 bytes | 257 | start | 56.556 | 62.425 | 50.285 |
| match, miss | 18,558 bytes | 257 | offset | 57.098 | 53.375 | 64.349 |
| match, miss | 18,558 bytes | 263 | start | 52.213 | 51.753 | 54.870 |
| match, miss | 18,558 bytes | 263 | offset | 53.966 | 60.297 | 49.930 |
| miss, match | Uncapped | 257 | start | 70.600 | 54.043 | 55.288 |
| miss, match | Uncapped | 257 | offset | 59.780 | 56.336 | 51.755 |
| miss, match | Uncapped | 263 | start | 55.216 | 56.193 | 48.026 |
| miss, match | Uncapped | 263 | offset | 58.222 | 54.471 | 55.376 |
| miss, match | 12,378 bytes | 257 | start | 67.822 | 60.046 | 61.736 |
| miss, match | 12,378 bytes | 257 | offset | 61.816 | 61.720 | 57.734 |
| miss, match | 12,378 bytes | 263 | start | 61.334 | 59.223 | 53.632 |
| miss, match | 12,378 bytes | 263 | offset | 64.072 | 59.314 | 68.593 |
| miss, match | 18,558 bytes | 257 | start | 59.532 | 53.020 | 61.543 |
| miss, match | 18,558 bytes | 257 | offset | 61.970 | 54.640 | 53.397 |
| miss, match | 18,558 bytes | 263 | start | 56.863 | 59.412 | 51.839 |
| miss, match | 18,558 bytes | 263 | offset | 58.153 | 53.864 | 56.609 |
| miss, miss | Uncapped | 257 | start | 48.760 | 50.808 | 48.930 |
| miss, miss | Uncapped | 257 | offset | 52.426 | 57.564 | 54.824 |
| miss, miss | Uncapped | 263 | start | 56.946 | 51.068 | 55.900 |
| miss, miss | Uncapped | 263 | offset | 49.755 | 51.021 | 47.898 |
| miss, miss | 12,378 bytes | 257 | start | 53.965 | 62.197 | 54.186 |
| miss, miss | 12,378 bytes | 257 | offset | 59.520 | 58.102 | 57.288 |
| miss, miss | 12,378 bytes | 263 | start | 60.489 | 60.390 | 68.561 |
| miss, miss | 12,378 bytes | 263 | offset | 56.338 | 63.767 | 54.302 |
| miss, miss | 18,558 bytes | 257 | start | 52.511 | 54.379 | 54.502 |
| miss, miss | 18,558 bytes | 257 | offset | 53.252 | 57.901 | 52.609 |
| miss, miss | 18,558 bytes | 263 | start | 60.613 | 57.803 | 56.607 |
| miss, miss | 18,558 bytes | 263 | offset | 55.613 | 59.805 | 49.534 |

## Matched verification results

Each observation alternated the two readers within 15 groups of 24 decisions. The builds used the same flags, fixtures, warm files, and CPU within a pass. Encoded fixtures were reused across read modes in each pass. Fresh processes varied library load order across passes. Passes a and b ran on CPU 1. Passes d and e ran on CPU 2. Passes f and g ran on CPU 3. Pass c ran on CPU 3. The five-vCPU host had a four-CPU cgroup budget, and the parallel exact suites initially shared CPU 0. The pooled ratio is the median of the baseline-to-candidate ratios across three seeds and all complete passes for that cap. Timing includes opening the file, hashing, membership, reads, framing, and replay. GCC 14.2.0 and Python 3.12.14 ran on an x86-64 KVM guest with an Intel Xeon Platinum 8573C.

Use the final reader returned by `compile_checks` with the same flags as the independent baseline. Build the verifier and bindings from `8ff45b9` separately and use this branch's fixtures for both builds. At the capped settings the prior controls are the interleaved and paired schedules, cold and same-period templates, and the crowded-anchor, repeated-row, pair, six-row, neighbor, later-separator, overlapping-period, tied-later-window, masked-witness, misleading-first-witness, misleading-later-witness, unresolved-third-window, moving-witness, misleading-scan, short-window-majority, tied-eight-row, tied-ten-row, empty-eight-row, empty-ten-row, sole-rival ten-row, one- or two-vote eight-row deficit, the one-, two-, and three-vote four-row deficit cases, the split four-row votes, the neutral four-row patterns, and the positive four-row patterns. The uncapped grid uses all earlier workloads.

| Shared outcomes at 217 and 202 | Read mode | First period | Changed-row pattern | #207, µs | Bounded overlap filter, µs | 61-bit ratio | 62-bit ratio | 63-bit ratio |
| --- | --- | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| match, match | Uncapped | 257 | start | 94.188–96.298 | 47.267–49.282 | 1.953× | 1.932× | 1.924× |
| match, match | Uncapped | 257 | offset | 92.510–96.390 | 47.496–48.205 | 1.913× | 1.906× | 1.921× |
| match, match | Uncapped | 263 | start | 92.401–95.256 | 48.065–48.852 | 1.933× | 1.892× | 1.937× |
| match, match | Uncapped | 263 | offset | 94.181–94.950 | 48.588–49.109 | 1.915× | 1.906× | 1.911× |
| match, miss | Uncapped | 257 | start | 93.345–96.679 | 48.764–50.370 | 1.890× | 1.888× | 1.887× |
| match, miss | Uncapped | 257 | offset | 92.266–95.897 | 48.255–48.989 | 1.917× | 1.907× | 1.896× |
| match, miss | Uncapped | 263 | start | 93.595–96.506 | 48.038–49.928 | 1.905× | 1.922× | 1.872× |
| match, miss | Uncapped | 263 | offset | 95.366–95.989 | 49.129–50.125 | 1.913× | 1.908× | 1.888× |
| miss, match | Uncapped | 257 | start | 93.746–96.902 | 49.456–50.211 | 1.939× | 1.867× | 1.865× |
| miss, match | Uncapped | 257 | offset | 91.349–98.752 | 47.645–50.160 | 1.916× | 1.883× | 1.870× |
| miss, match | Uncapped | 263 | start | 94.844–96.228 | 48.257–51.039 | 1.928× | 1.889× | 1.846× |
| miss, match | Uncapped | 263 | offset | 94.932–95.437 | 49.220–50.883 | 1.883× | 1.909× | 1.881× |
| miss, miss | Uncapped | 257 | start | 95.606–96.021 | 49.772–50.151 | 1.876× | 1.880× | 1.891× |
| miss, miss | Uncapped | 257 | offset | 91.864–95.504 | 48.309–49.122 | 1.927× | 1.890× | 1.894× |
| miss, miss | Uncapped | 263 | start | 92.470–96.479 | 48.962–50.549 | 1.929× | 1.884× | 1.884× |
| miss, miss | Uncapped | 263 | offset | 93.805–96.202 | 49.826–50.424 | 1.861× | 1.908× | 1.906× |
| match, match | 12,378 bytes | 257 | start | 103.574–106.833 | 40.294–41.289 | 2.605× | 2.542× | 2.544× |
| match, match | 12,378 bytes | 257 | offset | 104.690–106.506 | 40.702–41.506 | 2.563× | 2.558× | 2.511× |
| match, match | 12,378 bytes | 263 | start | 103.861–106.246 | 40.475–41.793 | 2.530× | 2.580× | 2.520× |
| match, match | 12,378 bytes | 263 | offset | 106.056–107.285 | 40.890–41.323 | 2.553× | 2.567× | 2.506× |
| match, miss | 12,378 bytes | 257 | start | 104.255–106.225 | 40.728–41.835 | 2.563× | 2.534× | 2.492× |
| match, miss | 12,378 bytes | 257 | offset | 105.453–107.410 | 41.712–42.350 | 2.536× | 2.533× | 2.487× |
| match, miss | 12,378 bytes | 263 | start | 105.704–106.329 | 40.927–42.908 | 2.567× | 2.519× | 2.488× |
| match, miss | 12,378 bytes | 263 | offset | 104.503–107.759 | 41.481–43.140 | 2.498× | 2.494× | 2.467× |
| miss, match | 12,378 bytes | 257 | start | 104.089–106.634 | 42.312–43.025 | 2.474× | 2.454× | 2.445× |
| miss, match | 12,378 bytes | 257 | offset | 105.523–107.878 | 41.875–43.187 | 2.494× | 2.452× | 2.490× |
| miss, match | 12,378 bytes | 263 | start | 104.878–105.518 | 41.413–42.486 | 2.582× | 2.488× | 2.491× |
| miss, match | 12,378 bytes | 263 | offset | 104.656–106.433 | 41.479–42.285 | 2.514× | 2.538× | 2.532× |
| miss, miss | 12,378 bytes | 257 | start | 103.726–107.815 | 41.424–42.959 | 2.534× | 2.411× | 2.491× |
| miss, miss | 12,378 bytes | 257 | offset | 104.046–106.609 | 41.790–43.125 | 2.497× | 2.443× | 2.451× |
| miss, miss | 12,378 bytes | 263 | start | 105.738–106.660 | 41.952–42.712 | 2.461× | 2.509× | 2.486× |
| miss, miss | 12,378 bytes | 263 | offset | 103.126–107.661 | 41.852–42.574 | 2.515× | 2.453× | 2.431× |
| match, match | 18,558 bytes | 257 | start | 98.401–101.755 | 40.448–42.131 | 2.388× | 2.411× | 2.396× |
| match, match | 18,558 bytes | 257 | offset | 99.683–101.021 | 40.818–41.796 | 2.404× | 2.386× | 2.406× |
| match, match | 18,558 bytes | 263 | start | 97.820–101.251 | 40.547–41.283 | 2.423× | 2.367× | 2.399× |
| match, match | 18,558 bytes | 263 | offset | 98.206–100.849 | 40.586–41.620 | 2.388× | 2.392× | 2.407× |
| match, miss | 18,558 bytes | 257 | start | 99.553–101.355 | 41.772–42.683 | 2.408× | 2.334× | 2.346× |
| match, miss | 18,558 bytes | 257 | offset | 100.247–100.536 | 42.266–43.408 | 2.364× | 2.362× | 2.285× |
| match, miss | 18,558 bytes | 263 | start | 97.281–102.034 | 41.055–41.932 | 2.378× | 2.336× | 2.329× |
| match, miss | 18,558 bytes | 263 | offset | 99.297–100.730 | 42.127–42.554 | 2.343× | 2.356× | 2.366× |
| miss, match | 18,558 bytes | 257 | start | 97.861–102.567 | 42.052–42.810 | 2.355× | 2.274× | 2.349× |
| miss, match | 18,558 bytes | 257 | offset | 98.571–100.784 | 41.629–42.244 | 2.303× | 2.341× | 2.337× |
| miss, match | 18,558 bytes | 263 | start | 97.115–100.667 | 41.700–42.740 | 2.361× | 2.308× | 2.315× |
| miss, match | 18,558 bytes | 263 | offset | 99.578–103.743 | 41.998–42.415 | 2.390× | 2.305× | 2.340× |
| miss, miss | 18,558 bytes | 257 | start | 99.141–103.095 | 42.012–43.147 | 2.350× | 2.302× | 2.341× |
| miss, miss | 18,558 bytes | 257 | offset | 98.337–100.794 | 41.839–42.970 | 2.348× | 2.275× | 2.276× |
| miss, miss | 18,558 bytes | 263 | start | 98.098–102.212 | 42.544–43.069 | 2.335× | 2.317× | 2.304× |
| miss, miss | 18,558 bytes | 263 | offset | 100.319–102.572 | 41.341–43.099 | 2.313× | 2.352× | 2.350× |

All 144 target cells reached **1.846–2.605×** pooled throughput. The lowest pooled control was 0.958×. The lowest individual control median was 0.836×. Of 29,001 individual control medians, 1,304 fell below 0.95×. Absolute latencies varied between the standalone baseline and the matched sweeps. The acceptance gates use the paired ratios collected within each matched sweep.

| Read mode | Prior control cells | Lowest pooled ratio vs. #207 | Workload at the minimum |
| --- | ---: | ---: | --- |
| Uncapped | 1527 | 0.958× | `agree148257-all-leading-periods-start`, 62 bits |
| 12,378 bytes | 1308 | 0.963× | `drop160263-all-leading-periods-offset`, 62 bits |
| 18,558 bytes | 1308 | 0.959× | `drop148257-all-leading-periods-offset`, 63 bits |

## Selection and exact proof

A unique earlier nominee can survive two later-witness outcomes. It can match the later witness itself, or the later witness can have no eligible match. In both cases the verifier first checks the exact overlap of the earlier nominee. A fit is enough to preserve it, including when another period would also fit. When the earlier overlap exceeds four differences, the verifier checks the other long periods admitted by the existing prefix and late recurrence probes. A unique fitting alternative can replace the earlier nominee. If the later witness matches the earlier nominee, the replacement must match there too. The earlier nomination survives zero or multiple fitting alternatives and an exclusive later match.

The overlap check only selects a candidate. Exact arithmetic verifies its full seed and every changed row before retention. Same-template record comparisons found four replay differences when both later windows match, five when one window misses, and six when both miss. The existing seven-row retained replay bound covers these cases. Both retained slots and the 24,720-byte staging array remain available.

## Verification and limits

The instrumented UBSan reader agreed with independent affine replay on 4,032 target decisions. These cover three seeds, all four witness families, both period orders, both row patterns, every width, and caps of 0, 37, 12,378, and 18,558 bytes. The instrumented checks kept the prior nominee on both-fit and neither-fit ties and when it alone matched the later witness. They verified invalid seed and changed rows, shorter recurrences, rejected hints, partial pipes, both retained slots, the 24,720-byte staging array, and one proof attempt per refill. Overlapping unread bytes were exercised at caps of 0 and 18,558 bytes.

All 12,429 prior streams agreed between the baseline and candidate. Of these, 108 existing tie streams reached the new filter. Each kept its earlier nomination. Only the overlap counters changed for those streams. All 53 repository unit tests passed.

The full uncapped UBSan suite passed at all three field widths. Run it with the following command.

```sh
python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py \
    --read-ahead --sanitize --checks-only
```

The timing ratios apply to the tested synthetic 512-row streams, field widths, period schedules, and read request limits. The overlap filter only considers the eligible long periods found by the existing recurrence probes.

## Next checkpoint

Keep the earlier and later witnesses distinct, then let an intervening window wrongly favor the earlier nominee. Test both the deciding window at row 202 and the preceding window at row 171, with either a shared match or a shared miss at the other window. Capture the 144-cell baseline before refining those early returns.
