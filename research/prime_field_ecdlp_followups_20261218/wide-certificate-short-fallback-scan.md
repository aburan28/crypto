# Exact retention when the fallback scan does not fit

For 471-, 472-, 473-, and 475-row records, both long periods pass the corroboration windows and match both intervening windows. The earlier witness nominates the intended period and the later witness nominates the rival. The fallback scan fails its space guard. Only the intended period fits the four-difference overlap budget.

For overlap `m = rows - 263`, the extra window starts at `floor(11m/16)`. The last of the three scan windows ends at `floor(m/2) + 40` including its four rows. At 471, 472, 473, and 475 record rows that end exceeds the extra-window start by one row. At 474 and 476 rows it equals the extra-window start and the scan fits.

## Baseline and acceptance criteria

Independently verify 2,304 target records and capture all 144 baseline cells against PR #216 before changing selection. Preserve the later nomination on both overlap ties, the 474- and 476-row scan controls, exact arithmetic proof, both retained slots, one proof attempt per refill, and 24,720 staging bytes. The grid crosses both period orders, both changed-row patterns, 61–63-bit fields, and caps of 0, 12,378, and 18,558 bytes. Require 1.25× pooled target throughput and 0.95× per pooled prior control. The prior controls include all 144 short deciding-window cells from PR #216.

## Baseline observations

All 2,304 target records matched both corroboration windows, both distinct nominations, shared matches at both intervening windows, the fallback-scan guard, and exact overlap bounds. A further 1,152 records exercised the 474- and 476-row scan controls. All streams passed affine replay. All 360 prior short-window fixture seeds produced identical rows to PR #216.

All 576 direct PR #216 probes selected the later rival when the scan did not fit. All 288 control probes reached the scan and selected the intended period. The independent UBSan build matched affine replay on 2,160 decisions across all three caps.

Build the PR #216 verifier at `192d295` separately using the final reader from `compile_checks` with reciprocal division and membership, exceptional reciprocal checks, tangent caching, segment policy, streaming, and read-ahead. Use seeds 133–135 and this branch's fixtures. Cell medians pool the three seed medians from 15 groups of eight decisions with rotating reader order. Timing used CPU 2, GCC 14.2.0, and Python 3.12.14 on an Intel Xeon Platinum 8573C.

The 144 cell medians ranged from 57.018 to 69.466 µs per 16-record stream.

| Rows per record | Read cap | First period | Changed-row pattern | 61 bits, µs | 62 bits, µs | 63 bits, µs |
| --- | --- | ---: | --- | ---: | ---: | ---: |
| 471 | Uncapped | 257 | start | 59.099 | 57.691 | 57.903 |
| 471 | Uncapped | 257 | offset | 60.663 | 59.077 | 58.133 |
| 471 | Uncapped | 263 | start | 57.795 | 57.833 | 57.635 |
| 471 | Uncapped | 263 | offset | 57.018 | 58.412 | 57.683 |
| 471 | 12,378 bytes | 257 | start | 65.873 | 65.775 | 63.889 |
| 471 | 12,378 bytes | 257 | offset | 65.356 | 64.978 | 64.584 |
| 471 | 12,378 bytes | 263 | start | 64.800 | 64.450 | 64.119 |
| 471 | 12,378 bytes | 263 | offset | 65.853 | 64.930 | 65.057 |
| 471 | 18,558 bytes | 257 | start | 64.072 | 62.476 | 62.342 |
| 471 | 18,558 bytes | 257 | offset | 63.139 | 63.333 | 63.511 |
| 471 | 18,558 bytes | 263 | start | 62.497 | 62.733 | 62.207 |
| 471 | 18,558 bytes | 263 | offset | 63.994 | 63.458 | 63.021 |
| 472 | Uncapped | 257 | start | 60.122 | 58.548 | 58.045 |
| 472 | Uncapped | 257 | offset | 60.494 | 57.780 | 59.399 |
| 472 | Uncapped | 263 | start | 59.235 | 58.385 | 57.946 |
| 472 | Uncapped | 263 | offset | 59.622 | 57.627 | 57.568 |
| 472 | 12,378 bytes | 257 | start | 69.466 | 65.075 | 64.478 |
| 472 | 12,378 bytes | 257 | offset | 64.456 | 64.831 | 65.205 |
| 472 | 12,378 bytes | 263 | start | 65.885 | 65.533 | 65.517 |
| 472 | 12,378 bytes | 263 | offset | 67.546 | 63.969 | 63.951 |
| 472 | 18,558 bytes | 257 | start | 62.833 | 63.279 | 63.170 |
| 472 | 18,558 bytes | 257 | offset | 61.619 | 62.484 | 62.755 |
| 472 | 18,558 bytes | 263 | start | 63.118 | 68.733 | 63.691 |
| 472 | 18,558 bytes | 263 | offset | 64.799 | 62.984 | 62.919 |
| 473 | Uncapped | 257 | start | 61.455 | 58.303 | 58.325 |
| 473 | Uncapped | 257 | offset | 58.331 | 57.746 | 58.346 |
| 473 | Uncapped | 263 | start | 58.078 | 58.199 | 57.781 |
| 473 | Uncapped | 263 | offset | 59.208 | 57.671 | 59.410 |
| 473 | 12,378 bytes | 257 | start | 65.442 | 65.273 | 64.623 |
| 473 | 12,378 bytes | 257 | offset | 67.298 | 64.676 | 64.433 |
| 473 | 12,378 bytes | 263 | start | 65.026 | 65.189 | 64.305 |
| 473 | 12,378 bytes | 263 | offset | 68.999 | 63.747 | 65.560 |
| 473 | 18,558 bytes | 257 | start | 63.523 | 63.175 | 62.637 |
| 473 | 18,558 bytes | 257 | offset | 63.686 | 62.091 | 62.667 |
| 473 | 18,558 bytes | 263 | start | 63.108 | 63.014 | 62.742 |
| 473 | 18,558 bytes | 263 | offset | 63.832 | 62.448 | 65.744 |
| 475 | Uncapped | 257 | start | 61.272 | 57.902 | 59.444 |
| 475 | Uncapped | 257 | offset | 64.504 | 58.267 | 58.256 |
| 475 | Uncapped | 263 | start | 60.089 | 59.049 | 57.929 |
| 475 | Uncapped | 263 | offset | 58.490 | 58.462 | 60.354 |
| 475 | 12,378 bytes | 257 | start | 64.959 | 64.616 | 64.998 |
| 475 | 12,378 bytes | 257 | offset | 65.628 | 64.460 | 65.581 |
| 475 | 12,378 bytes | 263 | start | 66.371 | 65.251 | 64.377 |
| 475 | 12,378 bytes | 263 | offset | 65.454 | 64.888 | 65.303 |
| 475 | 18,558 bytes | 257 | start | 64.561 | 62.991 | 64.115 |
| 475 | 18,558 bytes | 257 | offset | 64.824 | 63.447 | 62.764 |
| 475 | 18,558 bytes | 263 | start | 64.040 | 63.284 | 63.002 |
| 475 | 18,558 bytes | 263 | offset | 63.522 | 63.693 | 64.764 |

## Matched verification results

Each observation alternated the two readers within 15 groups of 24 decisions. The builds used the same flags, fixtures, warm files, and CPU within a pass. Encoded fixtures were reused across read modes in each pass. Fresh processes varied library load order across passes. Pass a ran on CPU 1. Pass b ran on CPU 1. Pass c ran on CPU 3. Pass d ran on CPU 2. Pass e ran on CPU 2. Pass f ran on CPU 3. Pass g ran on CPU 1. The five-vCPU host had a four-CPU cgroup budget, and the exact suites ran on CPU 0. The pooled ratio is the median of the baseline-to-candidate ratios across three seeds and all complete passes for that cap. Timing includes opening the file, hashing, membership, reads, framing, and replay. GCC 14.2.0 and Python 3.12.14 ran on an x86-64 KVM guest with an Intel Xeon Platinum 8573C.

Use the final reader returned by `compile_checks` with the same flags as the independent baseline. Build the verifier and bindings from `192d295` separately and use this branch's fixtures for both builds. At the capped settings the prior controls are the interleaved and paired schedules, cold and same-period templates, and the crowded-anchor, repeated-row, pair, six-row, neighbor, later-separator, overlapping-period, tied-later-window, masked-witness, misleading-first-witness, misleading-later-witness, unresolved-third-window, moving-witness, misleading-scan, short-window-majority, tied-eight-row, tied-ten-row, empty-eight-row, empty-ten-row, sole-rival ten-row, one- or two-vote eight-row deficit, the one-, two-, and three-vote four-row deficit cases, the split four-row votes, the neutral four-row patterns, the positive four-row patterns, the shared later-witness patterns, the misleading intervening-witness patterns, the shared earlier and later witness patterns, the misleading sole later-witness patterns, the overlooked fitting later-witness patterns, the misleading later-rival intervening-window patterns, the agreeing-rival patterns, the short-overlap patterns, and the short deciding-window patterns. The uncapped grid uses all earlier workloads.

| Rows per record | Read mode | First period | Changed-row pattern | #216, µs | Bounded overlap filter, µs | 61-bit ratio | 62-bit ratio | 63-bit ratio |
| --- | --- | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 471 | Uncapped | 257 | start | 110.684–110.734 | 48.060–49.058 | 2.283× | 2.270× | 2.272× |
| 471 | Uncapped | 257 | offset | 111.071–116.035 | 49.013–49.752 | 2.257× | 2.265× | 2.315× |
| 471 | Uncapped | 263 | start | 110.953–112.322 | 48.109–49.062 | 2.295× | 2.291× | 2.291× |
| 471 | Uncapped | 263 | offset | 110.108–111.721 | 48.336–49.622 | 2.293× | 2.256× | 2.257× |
| 472 | Uncapped | 257 | start | 109.525–112.494 | 47.986–49.764 | 2.312× | 2.317× | 2.280× |
| 472 | Uncapped | 257 | offset | 110.857–111.649 | 48.476–49.422 | 2.295× | 2.317× | 2.273× |
| 472 | Uncapped | 263 | start | 110.628–112.759 | 47.859–49.117 | 2.314× | 2.273× | 2.265× |
| 472 | Uncapped | 263 | offset | 110.373–113.211 | 48.282–49.326 | 2.267× | 2.275× | 2.317× |
| 473 | Uncapped | 257 | start | 110.216–112.253 | 48.482–49.413 | 2.302× | 2.313× | 2.280× |
| 473 | Uncapped | 257 | offset | 110.733–111.363 | 47.863–49.489 | 2.314× | 2.302× | 2.233× |
| 473 | Uncapped | 263 | start | 110.302–111.711 | 47.956–48.682 | 2.286× | 2.276× | 2.284× |
| 473 | Uncapped | 263 | offset | 109.851–113.117 | 48.393–49.521 | 2.243× | 2.274× | 2.299× |
| 475 | Uncapped | 257 | start | 111.469–113.449 | 48.741–49.539 | 2.320× | 2.290× | 2.290× |
| 475 | Uncapped | 257 | offset | 110.224–113.233 | 48.665–49.159 | 2.252× | 2.296× | 2.262× |
| 475 | Uncapped | 263 | start | 111.875–113.019 | 48.299–48.901 | 2.350× | 2.289× | 2.310× |
| 475 | Uncapped | 263 | offset | 111.553–113.012 | 49.123–49.676 | 2.283× | 2.296× | 2.267× |
| 471 | 12,378 bytes | 257 | start | 125.052–126.393 | 40.968–41.600 | 3.055× | 3.068× | 3.095× |
| 471 | 12,378 bytes | 257 | offset | 124.848–126.767 | 41.385–41.803 | 3.026× | 2.998× | 3.047× |
| 471 | 12,378 bytes | 263 | start | 123.767–127.258 | 40.501–41.335 | 3.052× | 3.027× | 3.082× |
| 471 | 12,378 bytes | 263 | offset | 123.199–123.958 | 41.301–41.725 | 2.986× | 2.992× | 2.974× |
| 472 | 12,378 bytes | 257 | start | 124.586–126.782 | 41.271–41.749 | 3.060× | 3.017× | 3.038× |
| 472 | 12,378 bytes | 257 | offset | 123.097–125.528 | 40.797–41.626 | 3.027× | 3.038× | 3.031× |
| 472 | 12,378 bytes | 263 | start | 124.619–125.665 | 40.829–41.265 | 3.032× | 3.010× | 3.001× |
| 472 | 12,378 bytes | 263 | offset | 124.904–127.612 | 41.483–42.579 | 3.032× | 2.979× | 3.001× |
| 473 | 12,378 bytes | 257 | start | 123.114–126.313 | 40.413–41.627 | 2.983× | 3.046× | 3.044× |
| 473 | 12,378 bytes | 257 | offset | 125.142–126.142 | 41.304–41.769 | 3.014× | 3.093× | 3.019× |
| 473 | 12,378 bytes | 263 | start | 123.069–128.631 | 40.733–41.434 | 3.023× | 3.076× | 3.010× |
| 473 | 12,378 bytes | 263 | offset | 123.486–124.999 | 40.667–41.875 | 3.064× | 3.036× | 2.968× |
| 475 | 12,378 bytes | 257 | start | 125.121–126.132 | 40.251–41.694 | 3.042× | 3.097× | 3.028× |
| 475 | 12,378 bytes | 257 | offset | 123.806–126.222 | 41.005–41.703 | 3.020× | 3.038× | 3.018× |
| 475 | 12,378 bytes | 263 | start | 124.742–130.805 | 40.609–42.369 | 3.096× | 3.097× | 3.058× |
| 475 | 12,378 bytes | 263 | offset | 125.132–128.629 | 41.550–42.140 | 3.013× | 3.004× | 3.046× |
| 471 | 18,558 bytes | 257 | start | 121.992–123.388 | 40.279–41.465 | 3.012× | 3.002× | 2.991× |
| 471 | 18,558 bytes | 257 | offset | 119.122–123.104 | 40.597–41.690 | 3.021× | 2.982× | 2.916× |
| 471 | 18,558 bytes | 263 | start | 120.608–121.839 | 40.277–41.006 | 2.979× | 2.978× | 3.034× |
| 471 | 18,558 bytes | 263 | offset | 119.867–122.468 | 40.747–41.000 | 2.973× | 2.988× | 2.955× |
| 472 | 18,558 bytes | 257 | start | 121.802–123.278 | 40.431–40.993 | 3.036× | 2.998× | 3.013× |
| 472 | 18,558 bytes | 257 | offset | 119.387–122.289 | 40.263–41.892 | 2.969× | 2.989× | 2.986× |
| 472 | 18,558 bytes | 263 | start | 121.941–124.403 | 40.607–40.824 | 3.001× | 3.064× | 2.995× |
| 472 | 18,558 bytes | 263 | offset | 120.035–123.907 | 40.070–41.361 | 2.955× | 3.018× | 3.011× |
| 473 | 18,558 bytes | 257 | start | 121.705–124.443 | 40.210–41.150 | 3.007× | 2.973× | 2.977× |
| 473 | 18,558 bytes | 257 | offset | 119.976–122.456 | 40.355–41.309 | 2.971× | 2.965× | 2.963× |
| 473 | 18,558 bytes | 263 | start | 121.189–123.756 | 40.477–41.423 | 3.005× | 2.998× | 2.942× |
| 473 | 18,558 bytes | 263 | offset | 120.782–122.751 | 40.974–41.270 | 2.956× | 2.946× | 2.999× |
| 475 | 18,558 bytes | 257 | start | 122.078–123.456 | 40.513–41.618 | 3.028× | 3.041× | 2.962× |
| 475 | 18,558 bytes | 257 | offset | 122.894–125.007 | 40.508–41.559 | 2.973× | 2.966× | 3.020× |
| 475 | 18,558 bytes | 263 | start | 121.841–124.601 | 40.374–41.589 | 2.997× | 3.040× | 3.004× |
| 475 | 18,558 bytes | 263 | offset | 121.630–125.501 | 41.040–42.414 | 3.018× | 3.049× | 2.945× |

All 144 target cells reached **2.233–3.097×** pooled throughput. The lowest pooled control was 0.9627×. The lowest individual control median was 0.523×. Of 38,073 individual control medians, 1,305 fell below 0.95×. The minimum came from pass b, 18,558 bytes, `fittinglatermissmatch257-all-leading-periods-start` at 62 bits. That cell pooled to 0.9952×.

| Read mode | Prior control cells | Lowest pooled ratio vs. #216 | Workload at the minimum |
| --- | ---: | ---: | --- |
| Uncapped | 1959 | 0.971× | `positivemissearlyearly257-all-leading-periods-offset`, 62 bits |
| 12,378 bytes | 1740 | 0.963× | `rescuemissmiss257-all-leading-periods-start`, 61 bits |
| 18,558 bytes | 1740 | 0.966× | `fittinglatermissmiss257-all-leading-periods-offset`, 61 bits |

## Selection and exact proof

When the fallback scan cannot fit before the extra window, the selector checks the later nominee against the four-difference aligned overlap budget. If the later nominee fails and the earlier nominee fits, it selects the earlier period. Both-fit and neither-fit cases preserve the later nomination. The 474- and 476-row controls still reach the scan and select the intended period.

The overlap comparison selects the candidate for retention. The seed and changed rows still require full arithmetic proof before either retained slot changes.

## Verification and limits

All 4,032 primary instrumented UBSan target decisions agreed with affine replay at read caps of 0, 37, 12,378, and 18,558 bytes. The 1,728 paired selector probes covered the sole fit and both ties across all seeds and held periods. All 288 paired 474- and 476-row probes reached the scan and chose the intended period in both builds. Replay also covered 216 control decisions, 864 additional tie and rejected-hint decisions, and 18 partial-pipe cases.

Instrumentation checked unread bytes and retained state after rejected hints, both retained slots, one proof attempt per refill, and the 24,720-byte staging array. All four target sizes exercised both slots at the three timing caps and exercised overlapping unread bytes at caps of 0 and 18,558 bytes. Exact replay included malformed seed and tail rows, shorter recurrences, and truncated headers and bodies.

All 16,317 prior stream decisions and instrumented counters matched PR #216. All 108 prior streams with seven retained replay differences continued to exercise that path.

All 53 repository and tracking-tool unit tests passed. The full uncapped UBSan replay suite passed across all three field widths. Run it with this command.

```sh
python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py \
    --read-ahead --sanitize --checks-only
```

Each pooled timing cell includes 21 paired seed observations from seven complete passes. All observations were retained. Treating each logged time as rounded to the nearest 0.001 µs puts the lowest pooled control at or above 0.962642× and the lowest target at or above 2.232834×. Individual pass medians varied substantially. The throughput estimates apply to the synthetic target records, field widths, and read caps tested here. The 474- and 476-row streams were exact controls. The target-only pilot was excluded from the acceptance pool.

## Next checkpoint

Construct 474-, 480-, 486-, and 490-row streams with distinct witness nominations and shared matches at both intervening windows. Their third scan windows have 4, 5, 6, and 7 rows available before the extra window, so the four-row scan fits and the eight-row extension cannot run. Require three exclusive scan votes, with two favoring the later rival, and only the earlier intended period within the four-difference overlap budget. Use 496- and 498-row controls, where eight rows fit exactly. Independently verify 2,304 records across both period orders, both changed-row patterns, and 61–63-bit fields. Capture the 144-cell PR #217 baseline across the three read caps before changing selection.
