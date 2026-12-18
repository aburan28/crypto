# Exact retention when an intervening witness favors the earlier rival

The witness at row 186 uniquely nominates the rival, and the witness at row 217 uniquely nominates the true period. Either row 202 or row 171 then matches the rival alone. The other window matches both periods or misses both. In all four fixtures the true period has four exact overlap differences and the rival has more than four.

## Baseline and acceptance criteria

Independently verify 2,304 records and capture the PR #208 baseline before changing either intervening decision. The 144 timing cells cover four witness patterns, both period orders, both changed-row patterns, 61–63-bit fields, and read caps 0, 12,378, and 18,558 bytes. Require at least 1.25× pooled target throughput and 0.95× per prior control. The prior controls include all 144 shared later-witness cells from PR #208. Verify the full proof, earlier nomination on both ties, both retained slots, one proof attempt per refill, and 24,720 staging bytes.

## Baseline observations

All 2,304 records matched the distinct witness nominations, the intervening windows, and exact overlap bounds. Every stream passed affine replay. Comparing distinct records of one template found four retained replay differences for a shared match and five for a shared miss.

All 576 direct PR #208 probes kept the earlier rival across both misleading intervening windows. The independent UBSan build matched affine replay on 2,160 decisions across all three caps.

Build the PR #208 verifier at `0d0722e` separately using the final reader from `compile_checks` with reciprocal division and membership, exceptional reciprocal checks, tangent caching, segment policy, streaming, and read-ahead. Use seeds 133–135 and this branch's fixtures. Cell medians pool the three seed medians from 15 groups of eight decisions with rotating reader order. Timing used CPU 2, GCC 14.2.0, and Python 3.12.14 on an Intel Xeon Platinum 8573C.

The 144 cell medians ranged from 46.577 to 64.189 µs per 16-record stream.

| Misleading window and shared outcome | Read cap | First period | Changed-row pattern | 61 bits, µs | 62 bits, µs | 63 bits, µs |
| --- | --- | ---: | --- | ---: | ---: | ---: |
| decision, match | Uncapped | 257 | start | 49.945 | 46.577 | 55.052 |
| decision, match | Uncapped | 257 | offset | 52.727 | 48.971 | 50.361 |
| decision, match | Uncapped | 263 | start | 49.387 | 51.980 | 49.924 |
| decision, match | Uncapped | 263 | offset | 52.876 | 61.655 | 52.239 |
| decision, match | 12,378 bytes | 257 | start | 57.317 | 53.158 | 62.300 |
| decision, match | 12,378 bytes | 257 | offset | 58.771 | 56.521 | 56.977 |
| decision, match | 12,378 bytes | 263 | start | 56.672 | 57.436 | 55.466 |
| decision, match | 12,378 bytes | 263 | offset | 61.627 | 63.090 | 58.410 |
| decision, match | 18,558 bytes | 257 | start | 53.521 | 53.517 | 55.481 |
| decision, match | 18,558 bytes | 257 | offset | 58.959 | 48.607 | 53.276 |
| decision, match | 18,558 bytes | 263 | start | 54.070 | 49.637 | 53.596 |
| decision, match | 18,558 bytes | 263 | offset | 52.794 | 58.569 | 58.725 |
| decision, miss | Uncapped | 257 | start | 51.539 | 50.951 | 56.487 |
| decision, miss | Uncapped | 257 | offset | 52.730 | 50.582 | 50.622 |
| decision, miss | Uncapped | 263 | start | 49.281 | 50.991 | 48.612 |
| decision, miss | Uncapped | 263 | offset | 49.409 | 49.177 | 54.088 |
| decision, miss | 12,378 bytes | 257 | start | 54.795 | 56.359 | 62.790 |
| decision, miss | 12,378 bytes | 257 | offset | 55.932 | 55.005 | 58.030 |
| decision, miss | 12,378 bytes | 263 | start | 58.300 | 57.548 | 54.290 |
| decision, miss | 12,378 bytes | 263 | offset | 56.901 | 55.219 | 54.801 |
| decision, miss | 18,558 bytes | 257 | start | 51.877 | 52.668 | 57.757 |
| decision, miss | 18,558 bytes | 257 | offset | 54.607 | 52.618 | 52.967 |
| decision, miss | 18,558 bytes | 263 | start | 53.367 | 52.195 | 52.348 |
| decision, miss | 18,558 bytes | 263 | offset | 52.230 | 52.647 | 53.003 |
| extra, match | Uncapped | 257 | start | 58.167 | 55.672 | 49.343 |
| extra, match | Uncapped | 257 | offset | 49.731 | 51.692 | 52.184 |
| extra, match | Uncapped | 263 | start | 49.678 | 53.582 | 51.573 |
| extra, match | Uncapped | 263 | offset | 49.113 | 50.677 | 47.717 |
| extra, match | 12,378 bytes | 257 | start | 64.189 | 59.797 | 54.510 |
| extra, match | 12,378 bytes | 257 | offset | 56.668 | 56.353 | 62.180 |
| extra, match | 12,378 bytes | 263 | start | 54.538 | 56.837 | 54.699 |
| extra, match | 12,378 bytes | 263 | offset | 56.739 | 57.157 | 53.501 |
| extra, match | 18,558 bytes | 257 | start | 55.404 | 59.409 | 52.268 |
| extra, match | 18,558 bytes | 257 | offset | 52.108 | 59.822 | 52.538 |
| extra, match | 18,558 bytes | 263 | start | 51.276 | 52.157 | 58.559 |
| extra, match | 18,558 bytes | 263 | offset | 53.089 | 51.235 | 51.423 |
| extra, miss | Uncapped | 257 | start | 54.005 | 50.312 | 49.489 |
| extra, miss | Uncapped | 257 | offset | 49.540 | 54.722 | 49.050 |
| extra, miss | Uncapped | 263 | start | 49.748 | 50.859 | 54.066 |
| extra, miss | Uncapped | 263 | offset | 47.531 | 53.293 | 50.738 |
| extra, miss | 12,378 bytes | 257 | start | 56.794 | 54.179 | 55.257 |
| extra, miss | 12,378 bytes | 257 | offset | 55.971 | 57.872 | 54.731 |
| extra, miss | 12,378 bytes | 263 | start | 58.554 | 53.988 | 54.871 |
| extra, miss | 12,378 bytes | 263 | offset | 58.466 | 56.536 | 54.248 |
| extra, miss | 18,558 bytes | 257 | start | 53.846 | 53.104 | 52.437 |
| extra, miss | 18,558 bytes | 257 | offset | 53.367 | 56.573 | 52.365 |
| extra, miss | 18,558 bytes | 263 | start | 51.949 | 55.645 | 57.702 |
| extra, miss | 18,558 bytes | 263 | offset | 51.415 | 52.945 | 52.285 |

## Matched verification results

Each observation alternated the two readers within 15 groups of 24 decisions. The builds used the same flags, fixtures, warm files, and CPU within a pass. Encoded fixtures were reused across read modes in each pass. Fresh processes varied library load order across passes. Passes a and b ran on CPU 1. Passes d and e ran on CPU 2. Passes f and g ran on CPU 3. Pass c ran on CPU 3. The five-vCPU host had a four-CPU cgroup budget, and the parallel exact suites initially shared CPU 0. The pooled ratio is the median of the baseline-to-candidate ratios across three seeds and all complete passes for that cap. Timing includes opening the file, hashing, membership, reads, framing, and replay. GCC 14.2.0 and Python 3.12.14 ran on an x86-64 KVM guest with an Intel Xeon Platinum 8573C.

Use the final reader returned by `compile_checks` with the same flags as the independent baseline. Build the verifier and bindings from `0d0722e` separately and use this branch's fixtures for both builds. At the capped settings the prior controls are the interleaved and paired schedules, cold and same-period templates, and the crowded-anchor, repeated-row, pair, six-row, neighbor, later-separator, overlapping-period, tied-later-window, masked-witness, misleading-first-witness, misleading-later-witness, unresolved-third-window, moving-witness, misleading-scan, short-window-majority, tied-eight-row, tied-ten-row, empty-eight-row, empty-ten-row, sole-rival ten-row, one- or two-vote eight-row deficit, the one-, two-, and three-vote four-row deficit cases, the split four-row votes, the neutral four-row patterns, the positive four-row patterns, and the shared later-witness patterns. The uncapped grid uses all earlier workloads.

| Misleading window and shared outcome | Read mode | First period | Changed-row pattern | #208, µs | Bounded overlap filter, µs | 61-bit ratio | 62-bit ratio | 63-bit ratio |
| --- | --- | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| decision, match | Uncapped | 257 | start | 95.231–100.288 | 47.760–50.811 | 1.986× | 1.946× | 1.973× |
| decision, match | Uncapped | 257 | offset | 95.597–98.559 | 47.440–50.227 | 1.963× | 1.970× | 1.944× |
| decision, match | Uncapped | 263 | start | 95.353–97.941 | 49.015–49.521 | 1.929× | 1.953× | 1.921× |
| decision, match | Uncapped | 263 | offset | 95.142–97.134 | 48.130–49.217 | 1.959× | 1.898× | 1.955× |
| decision, miss | Uncapped | 257 | start | 96.931–99.537 | 50.006–50.643 | 1.894× | 1.913× | 1.939× |
| decision, miss | Uncapped | 257 | offset | 93.544–99.596 | 48.779–51.402 | 1.920× | 1.918× | 1.950× |
| decision, miss | Uncapped | 263 | start | 95.012–98.321 | 49.286–50.962 | 1.912× | 1.934× | 1.895× |
| decision, miss | Uncapped | 263 | offset | 94.106–95.640 | 48.956–51.474 | 1.885× | 1.905× | 1.904× |
| extra, match | Uncapped | 257 | start | 93.209–96.553 | 48.042–49.133 | 2.009× | 1.927× | 1.955× |
| extra, match | Uncapped | 257 | offset | 96.414–99.763 | 49.496–50.302 | 1.968× | 1.908× | 1.928× |
| extra, match | Uncapped | 263 | start | 97.129–97.668 | 47.821–50.272 | 1.957× | 1.985× | 1.929× |
| extra, match | Uncapped | 263 | offset | 94.185–96.174 | 47.589–48.701 | 1.956× | 1.943× | 1.955× |
| extra, miss | Uncapped | 257 | start | 94.979–96.755 | 49.557–50.685 | 1.890× | 1.893× | 1.937× |
| extra, miss | Uncapped | 257 | offset | 96.595–97.830 | 49.631–51.415 | 1.959× | 1.906× | 1.884× |
| extra, miss | Uncapped | 263 | start | 97.115–99.594 | 50.036–50.645 | 1.981× | 1.938× | 1.941× |
| extra, miss | Uncapped | 263 | offset | 96.838–100.771 | 49.983–51.749 | 1.927× | 1.937× | 1.895× |
| decision, match | 12,378 bytes | 257 | start | 106.492–112.552 | 40.867–41.983 | 2.590× | 2.552× | 2.614× |
| decision, match | 12,378 bytes | 257 | offset | 105.216–110.304 | 40.205–41.788 | 2.672× | 2.616× | 2.573× |
| decision, match | 12,378 bytes | 263 | start | 107.005–109.972 | 40.553–42.485 | 2.588× | 2.645× | 2.604× |
| decision, match | 12,378 bytes | 263 | offset | 107.105–114.028 | 41.136–43.885 | 2.565× | 2.567× | 2.549× |
| decision, miss | 12,378 bytes | 257 | start | 106.527–110.067 | 41.342–43.768 | 2.562× | 2.590× | 2.476× |
| decision, miss | 12,378 bytes | 257 | offset | 108.855–110.172 | 42.309–42.831 | 2.560× | 2.456× | 2.514× |
| decision, miss | 12,378 bytes | 263 | start | 108.065–109.608 | 42.389–42.582 | 2.546× | 2.570× | 2.522× |
| decision, miss | 12,378 bytes | 263 | offset | 107.529–111.532 | 42.588–43.128 | 2.530× | 2.532× | 2.513× |
| extra, match | 12,378 bytes | 257 | start | 105.182–108.037 | 40.397–41.938 | 2.545× | 2.557× | 2.582× |
| extra, match | 12,378 bytes | 257 | offset | 107.409–110.782 | 41.093–42.589 | 2.565× | 2.563× | 2.592× |
| extra, match | 12,378 bytes | 263 | start | 108.299–108.595 | 40.831–41.514 | 2.613× | 2.624× | 2.579× |
| extra, match | 12,378 bytes | 263 | offset | 107.786–109.190 | 40.945–42.155 | 2.560× | 2.591× | 2.609× |
| extra, miss | 12,378 bytes | 257 | start | 107.015–110.038 | 42.159–43.345 | 2.505× | 2.483× | 2.540× |
| extra, miss | 12,378 bytes | 257 | offset | 107.857–111.579 | 40.968–43.100 | 2.553× | 2.480× | 2.613× |
| extra, miss | 12,378 bytes | 263 | start | 108.680–111.774 | 41.973–42.929 | 2.569× | 2.545× | 2.491× |
| extra, miss | 12,378 bytes | 263 | offset | 106.555–109.610 | 42.455–44.614 | 2.544× | 2.467× | 2.494× |
| decision, match | 18,558 bytes | 257 | start | 102.395–104.004 | 41.628–41.967 | 2.503× | 2.399× | 2.464× |
| decision, match | 18,558 bytes | 257 | offset | 101.571–103.878 | 41.610–41.676 | 2.522× | 2.463× | 2.427× |
| decision, match | 18,558 bytes | 263 | start | 101.242–103.250 | 41.816–42.211 | 2.417× | 2.454× | 2.360× |
| decision, match | 18,558 bytes | 263 | offset | 98.376–101.895 | 40.540–41.693 | 2.445× | 2.456× | 2.348× |
| decision, miss | 18,558 bytes | 257 | start | 101.649–101.999 | 42.472–42.807 | 2.383× | 2.355× | 2.378× |
| decision, miss | 18,558 bytes | 257 | offset | 100.509–104.651 | 42.138–43.351 | 2.399× | 2.338× | 2.353× |
| decision, miss | 18,558 bytes | 263 | start | 99.031–102.567 | 42.176–44.594 | 2.359× | 2.374× | 2.340× |
| decision, miss | 18,558 bytes | 263 | offset | 101.417–103.506 | 41.265–43.441 | 2.399× | 2.374× | 2.395× |
| extra, match | 18,558 bytes | 257 | start | 101.866–104.653 | 41.258–42.360 | 2.423× | 2.425× | 2.464× |
| extra, match | 18,558 bytes | 257 | offset | 102.327–104.318 | 41.689–42.436 | 2.440× | 2.437× | 2.423× |
| extra, match | 18,558 bytes | 263 | start | 101.676–103.799 | 40.770–41.754 | 2.401× | 2.470× | 2.465× |
| extra, match | 18,558 bytes | 263 | offset | 100.065–102.824 | 40.596–42.471 | 2.468× | 2.435× | 2.368× |
| extra, miss | 18,558 bytes | 257 | start | 101.304–104.997 | 42.388–44.041 | 2.389× | 2.375× | 2.389× |
| extra, miss | 18,558 bytes | 257 | offset | 99.994–102.646 | 41.368–43.105 | 2.368× | 2.370× | 2.381× |
| extra, miss | 18,558 bytes | 263 | start | 101.008–103.748 | 42.373–42.999 | 2.356× | 2.388× | 2.358× |
| extra, miss | 18,558 bytes | 263 | offset | 99.939–105.021 | 42.255–42.894 | 2.322× | 2.441× | 2.360× |

All 144 target cells reached **1.884–2.672×** pooled throughput. The lowest pooled control was 0.9548×. The lowest individual control median was 0.837×. Of 30,009 individual control medians, 1,796 fell below 0.95×.

| Read mode | Prior control cells | Lowest pooled ratio vs. #208 | Workload at the minimum |
| --- | ---: | ---: | --- |
| Uncapped | 1575 | 0.962× | `positivematchearlymatch263-all-leading-periods-start`, 63 bits |
| 12,378 bytes | 1356 | 0.955× | `neither263-all-leading-periods-offset`, 63 bits |
| 18,558 bytes | 1356 | 0.962× | `positiveearlymatchmatch257-all-leading-periods-start`, 62 bits |

## Selection and exact proof

When the deciding window at row 202 or the preceding window at row 171 favors the earlier nominee alone, check that nominee's complete aligned overlap first. The earlier period stays selected if it fits the four-change budget, including when both periods fit. If the earlier period fails, check the distinct later nominee and select it only if it fits. If neither fits, keep the earlier nominee. Unique matches for the later nominee at either intervening window follow the existing path.

The overlap check nominates a period. Independent arithmetic verifies the full seed and each changed row before retention. For two records from the same template, the replay difference count is four when the other intervening witness matches both periods and five when it misses both. The seven-row retained replay budget covers both cases.

## Verification and limits

The instrumented UBSan reader agreed with affine replay on 4,032 decisions across all seeds and the 0, 37, 12,378, and 18,558-byte caps. Instrumentation confirmed both overlap ties, rejected hints, invalid seed and changed rows, shorter recurrences, partial pipes, both retained slots, the 24,720-byte staging array, and one proof attempt per refill. Overlapping unread bytes were verified at caps 0 and 18,558. All 53 repository unit tests passed.

All 12,861 prior stream decisions matched the independent PR #208 reader. The new filter ran in 324 prior streams from the `reverse`, `both`, and `neither` families. Each kept the earlier nominee. Among the pre-existing counters, only the overlap checks and located differences changed. All 108 streams that needed the seven-difference retained replay path continued to use it.

The full uncapped UBSan suite passed at all three field widths. Run it with the following command.

```sh
python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py \
    --read-ahead --sanitize --checks-only
```

The throughput results apply to synthetic 512-row streams on the tested field widths, period schedules, and read request limits. The paired ratios pool measurements taken within the same pass. Absolute timings varied between the standalone baseline and the matched sweeps.

## Next checkpoint

Make the earlier and later witnesses each match both periods or miss both periods. Verify the exact overlap bounds and preferred-period fallback in 2,304 records, then capture all 144 baseline cells before changing selector behavior.
