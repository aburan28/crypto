# Exact retention when the scan continuation does not fit

The two witness windows nominate distinct periods. Both periods match the intervening windows. The first two fallback scan windows match only the later rival, and the third matches only the earlier intended period. The first rival vote and the intended vote both survive eight-row extension, leaving a tie. Only the intended period fits the four-difference overlap budget.

For overlap `m = rows - 263`, the third scan window starts at `floor(m/2) + 36` and the extra window starts at `floor(11m/16)`. The gap is 8, 8, 9, or 9 rows at 496, 498, 502, or 503 record rows. The eight-row extension fits in every case and the two-row continuation cannot run. At 506 and 508 rows the gap is ten rows. The intended vote alone continues in those two controls.

## Baseline and acceptance criteria

Independently verify 2,304 target records and capture 144 baseline timing cells against PR #218 before changing selection. Cross both period orders, both changed-row patterns, 61–63-bit fields, and caps of 0, 12,378, and 18,558 bytes. Preserve the later nomination on both overlap ties and the outcome of the 506- and 508-row controls. Require full arithmetic proof, both retained slots, one proof attempt per refill, and 24,720 staging bytes. Check malformed rows, rejected hints, shorter recurrences, overlapping unread bytes, and partial reads with affine replay and UBSan. Require 1.25× pooled target throughput and 0.95× per pooled prior control, including all 144 PR #218 target cells.

## Baseline observations

All 2,304 target records passed the corroboration and witness checks, produced the two-to-one scan vote, and produced one surviving eight-row vote per nominee. The continuation guard applied to every target record, and only the intended period met the exact overlap budget. A further 1,152 records exercised the 506- and 508-row continuation controls. All streams passed affine replay.

All 576 direct PR #218 probes selected the later rival when the continuation did not fit. All 288 control probes reached the two-row continuation and selected the intended period. The independent UBSan build matched affine replay on 2,160 decisions across all three caps. All 792 prior fixture batches from the four short-window families produced identical rows to PR #218.

Build the PR #218 verifier at `6edc3cfd407ec2c437f203533cfcfc6eeeca4af3` separately using the final reader from `compile_checks` with reciprocal division and membership, exceptional reciprocal checks, tangent caching, segment policy, streaming, and read-ahead. Use seeds 133–135 and this branch's fixtures. Cell medians pool the three seed medians from 15 groups of eight decisions with rotating reader order. Timing used CPU 2, GCC 14.2.0, and Python 3.12.14 on an Intel Xeon Platinum 8573C.

The 144 cell medians ranged from 59.735 to 78.716 µs per 16-record stream. Evaluate the throughput gates with fresh paired baseline and candidate timings.

| Rows per record | Read cap | First period | Changed-row pattern | 61 bits, µs | 62 bits, µs | 63 bits, µs |
| --- | --- | ---: | --- | ---: | ---: | ---: |
| 496 | Uncapped | 257 | start | 65.516 | 62.187 | 59.834 |
| 496 | Uncapped | 257 | offset | 67.202 | 61.142 | 62.028 |
| 496 | Uncapped | 263 | start | 60.139 | 60.285 | 67.382 |
| 496 | Uncapped | 263 | offset | 60.401 | 59.780 | 62.333 |
| 496 | 12,378 bytes | 257 | start | 66.314 | 67.647 | 67.452 |
| 496 | 12,378 bytes | 257 | offset | 68.922 | 67.591 | 66.902 |
| 496 | 12,378 bytes | 263 | start | 66.923 | 66.047 | 68.201 |
| 496 | 12,378 bytes | 263 | offset | 67.477 | 66.089 | 67.357 |
| 496 | 18,558 bytes | 257 | start | 65.579 | 64.895 | 65.464 |
| 496 | 18,558 bytes | 257 | offset | 65.823 | 68.444 | 66.855 |
| 496 | 18,558 bytes | 263 | start | 65.732 | 65.497 | 66.585 |
| 496 | 18,558 bytes | 263 | offset | 66.026 | 66.610 | 64.595 |
| 498 | Uncapped | 257 | start | 62.026 | 66.468 | 61.641 |
| 498 | Uncapped | 257 | offset | 67.538 | 59.735 | 60.166 |
| 498 | Uncapped | 263 | start | 65.248 | 61.920 | 60.206 |
| 498 | Uncapped | 263 | offset | 62.619 | 61.436 | 61.362 |
| 498 | 12,378 bytes | 257 | start | 68.648 | 67.137 | 72.079 |
| 498 | 12,378 bytes | 257 | offset | 70.367 | 70.581 | 73.148 |
| 498 | 12,378 bytes | 263 | start | 68.005 | 75.238 | 67.246 |
| 498 | 12,378 bytes | 263 | offset | 66.793 | 70.067 | 68.408 |
| 498 | 18,558 bytes | 257 | start | 68.409 | 65.764 | 66.124 |
| 498 | 18,558 bytes | 257 | offset | 66.057 | 65.232 | 64.988 |
| 498 | 18,558 bytes | 263 | start | 71.052 | 70.502 | 65.261 |
| 498 | 18,558 bytes | 263 | offset | 64.550 | 70.294 | 67.773 |
| 502 | Uncapped | 257 | start | 63.450 | 60.715 | 65.157 |
| 502 | Uncapped | 257 | offset | 60.479 | 60.061 | 61.385 |
| 502 | Uncapped | 263 | start | 60.943 | 64.367 | 60.529 |
| 502 | Uncapped | 263 | offset | 65.476 | 62.157 | 61.357 |
| 502 | 12,378 bytes | 257 | start | 68.387 | 67.933 | 71.301 |
| 502 | 12,378 bytes | 257 | offset | 67.034 | 68.589 | 70.712 |
| 502 | 12,378 bytes | 263 | start | 72.652 | 70.122 | 68.987 |
| 502 | 12,378 bytes | 263 | offset | 72.748 | 72.722 | 67.144 |
| 502 | 18,558 bytes | 257 | start | 70.776 | 65.384 | 73.391 |
| 502 | 18,558 bytes | 257 | offset | 65.098 | 66.659 | 74.252 |
| 502 | 18,558 bytes | 263 | start | 67.323 | 68.738 | 69.293 |
| 502 | 18,558 bytes | 263 | offset | 66.457 | 69.782 | 66.569 |
| 503 | Uncapped | 257 | start | 62.997 | 61.405 | 63.335 |
| 503 | Uncapped | 257 | offset | 60.970 | 65.697 | 64.050 |
| 503 | Uncapped | 263 | start | 62.198 | 60.613 | 71.553 |
| 503 | Uncapped | 263 | offset | 62.917 | 60.546 | 60.519 |
| 503 | 12,378 bytes | 257 | start | 66.580 | 78.716 | 73.779 |
| 503 | 12,378 bytes | 257 | offset | 67.393 | 68.895 | 68.216 |
| 503 | 12,378 bytes | 263 | start | 67.012 | 69.308 | 73.540 |
| 503 | 12,378 bytes | 263 | offset | 67.132 | 69.701 | 67.324 |
| 503 | 18,558 bytes | 257 | start | 66.022 | 70.637 | 67.183 |
| 503 | 18,558 bytes | 257 | offset | 65.604 | 71.391 | 72.228 |
| 503 | 18,558 bytes | 263 | start | 66.586 | 66.747 | 67.948 |
| 503 | 18,558 bytes | 263 | offset | 69.013 | 65.770 | 66.131 |

## Matched verification results

Each observation alternated the two readers within 15 groups of 24 decisions. The builds used the same flags, fixtures, warm files, and CPU within a pass. Encoded fixtures were reused across read modes in each pass. Fresh processes varied library load order across passes. Pass a ran on CPU 1. Pass b ran on CPU 1. Pass c ran on CPU 3. Pass d ran on CPU 2. Pass e ran on CPU 2. Pass f ran on CPU 3. Pass g ran on CPU 1. The five-vCPU host had a four-CPU cgroup budget, and the exact suites ran on CPU 0. The pooled ratio is the median of the baseline-to-candidate ratios across three seeds and all complete passes for that cap. Timing includes opening the file, hashing, membership, reads, framing, and replay. GCC 14.2.0 and Python 3.12.14 ran on an x86-64 KVM guest with an Intel Xeon Platinum 8573C.

Use the final reader returned by `compile_checks` with the same flags as the independent baseline. Build the verifier and bindings from `6edc3cf` separately and use this branch's fixtures for both builds. At the capped settings the prior controls are the interleaved and paired schedules, cold and same-period templates, and the crowded-anchor, repeated-row, pair, six-row, neighbor, later-separator, overlapping-period, tied-later-window, masked-witness, misleading-first-witness, misleading-later-witness, unresolved-third-window, moving-witness, misleading-scan, short-window-majority, tied-eight-row, tied-ten-row, empty-eight-row, empty-ten-row, sole-rival ten-row, one- or two-vote eight-row deficit, the one-, two-, and three-vote four-row deficit cases, the split four-row votes, the neutral four-row patterns, the positive four-row patterns, the shared later-witness patterns, the misleading intervening-witness patterns, the shared earlier and later witness patterns, the misleading sole later-witness patterns, the overlooked fitting later-witness patterns, the misleading later-rival intervening-window patterns, the agreeing-rival patterns, the short-overlap patterns, the short deciding-window patterns, the short fallback-scan patterns, and the short scan-extension patterns. The uncapped grid uses all earlier workloads.

| Rows per record | Read mode | First period | Changed-row pattern | #218, µs | Bounded overlap filter, µs | 61-bit ratio | 62-bit ratio | 63-bit ratio |
| --- | --- | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 496 | Uncapped | 257 | start | 117.067–121.120 | 50.096–51.788 | 2.295× | 2.320× | 2.331× |
| 496 | Uncapped | 257 | offset | 115.236–118.427 | 50.521–50.747 | 2.359× | 2.304× | 2.280× |
| 496 | Uncapped | 263 | start | 117.092–120.351 | 50.826–51.747 | 2.324× | 2.353× | 2.308× |
| 496 | Uncapped | 263 | offset | 115.685–120.039 | 51.072–52.088 | 2.308× | 2.280× | 2.276× |
| 498 | Uncapped | 257 | start | 115.849–119.849 | 50.109–50.759 | 2.306× | 2.291× | 2.374× |
| 498 | Uncapped | 257 | offset | 115.769–117.986 | 49.456–52.066 | 2.312× | 2.304× | 2.312× |
| 498 | Uncapped | 263 | start | 116.723–118.436 | 49.834–51.004 | 2.299× | 2.320× | 2.314× |
| 498 | Uncapped | 263 | offset | 116.275–119.852 | 51.231–52.415 | 2.266× | 2.278× | 2.289× |
| 502 | Uncapped | 257 | start | 116.818–118.761 | 50.157–51.750 | 2.325× | 2.343× | 2.285× |
| 502 | Uncapped | 257 | offset | 117.726–119.855 | 49.317–51.948 | 2.301× | 2.259× | 2.355× |
| 502 | Uncapped | 263 | start | 116.315–119.549 | 50.914–51.093 | 2.324× | 2.321× | 2.318× |
| 502 | Uncapped | 263 | offset | 117.177–119.530 | 50.378–51.890 | 2.291× | 2.328× | 2.312× |
| 503 | Uncapped | 257 | start | 117.434–119.075 | 50.538–52.144 | 2.317× | 2.312× | 2.297× |
| 503 | Uncapped | 257 | offset | 116.615–119.753 | 50.788–51.858 | 2.322× | 2.309× | 2.332× |
| 503 | Uncapped | 263 | start | 118.918–120.422 | 51.250–52.213 | 2.346× | 2.336× | 2.295× |
| 503 | Uncapped | 263 | offset | 117.749–118.226 | 50.985–51.806 | 2.303× | 2.345× | 2.288× |
| 496 | 12,378 bytes | 257 | start | 130.197–133.844 | 42.804–44.386 | 3.116× | 3.079× | 3.080× |
| 496 | 12,378 bytes | 257 | offset | 131.698–134.141 | 42.733–43.767 | 3.054× | 3.107× | 3.043× |
| 496 | 12,378 bytes | 263 | start | 132.217–133.880 | 42.774–43.150 | 3.062× | 3.034× | 3.069× |
| 496 | 12,378 bytes | 263 | offset | 131.369–134.731 | 42.814–43.764 | 3.093× | 2.987× | 3.071× |
| 498 | 12,378 bytes | 257 | start | 130.274–132.972 | 41.896–43.766 | 3.087× | 3.143× | 3.046× |
| 498 | 12,378 bytes | 257 | offset | 132.259–136.450 | 42.324–44.236 | 3.067× | 3.068× | 3.051× |
| 498 | 12,378 bytes | 263 | start | 131.295–134.157 | 41.889–43.788 | 3.088× | 3.072× | 3.068× |
| 498 | 12,378 bytes | 263 | offset | 130.742–134.911 | 42.956–44.104 | 3.071× | 3.064× | 3.069× |
| 502 | 12,378 bytes | 257 | start | 133.606–136.346 | 42.788–43.473 | 3.090× | 3.130× | 3.086× |
| 502 | 12,378 bytes | 257 | offset | 130.650–134.315 | 42.381–42.927 | 3.085× | 3.069× | 3.106× |
| 502 | 12,378 bytes | 263 | start | 130.551–132.899 | 42.414–42.571 | 3.061× | 3.093× | 3.108× |
| 502 | 12,378 bytes | 263 | offset | 131.070–136.793 | 43.076–44.331 | 3.057× | 3.076× | 3.038× |
| 503 | 12,378 bytes | 257 | start | 129.413–133.038 | 42.131–43.075 | 3.147× | 3.107× | 3.131× |
| 503 | 12,378 bytes | 257 | offset | 131.434–134.050 | 43.156–44.444 | 3.117× | 3.124× | 3.015× |
| 503 | 12,378 bytes | 263 | start | 132.165–134.299 | 42.394–43.709 | 3.099× | 3.080× | 3.083× |
| 503 | 12,378 bytes | 263 | offset | 131.811–132.637 | 42.469–44.678 | 3.118× | 3.076× | 3.050× |
| 496 | 18,558 bytes | 257 | start | 127.872–131.441 | 42.046–44.079 | 3.040× | 3.103× | 3.050× |
| 496 | 18,558 bytes | 257 | offset | 129.797–132.482 | 42.884–43.910 | 3.043× | 3.031× | 3.068× |
| 496 | 18,558 bytes | 263 | start | 130.646–132.685 | 42.369–43.722 | 3.072× | 3.048× | 3.081× |
| 496 | 18,558 bytes | 263 | offset | 130.225–131.198 | 42.184–43.614 | 3.037× | 3.100× | 3.055× |
| 498 | 18,558 bytes | 257 | start | 130.497–133.902 | 42.355–43.239 | 3.050× | 3.060× | 3.004× |
| 498 | 18,558 bytes | 257 | offset | 129.383–134.772 | 41.986–44.678 | 3.104× | 3.055× | 2.886× |
| 498 | 18,558 bytes | 263 | start | 130.650–131.231 | 42.946–44.303 | 3.043× | 2.988× | 3.033× |
| 498 | 18,558 bytes | 263 | offset | 131.039–133.419 | 43.594–43.797 | 3.039× | 2.959× | 3.026× |
| 502 | 18,558 bytes | 257 | start | 131.872–136.872 | 43.049–43.366 | 3.103× | 3.121× | 3.146× |
| 502 | 18,558 bytes | 257 | offset | 130.619–133.782 | 41.868–45.073 | 3.001× | 3.069× | 3.066× |
| 502 | 18,558 bytes | 263 | start | 131.305–133.586 | 43.163–44.133 | 3.082× | 3.030× | 3.052× |
| 502 | 18,558 bytes | 263 | offset | 131.230–134.714 | 43.399–43.887 | 3.004× | 3.039× | 3.049× |
| 503 | 18,558 bytes | 257 | start | 129.587–134.461 | 42.078–45.973 | 3.030× | 3.138× | 3.089× |
| 503 | 18,558 bytes | 257 | offset | 130.236–133.316 | 42.348–44.088 | 3.031× | 3.114× | 3.165× |
| 503 | 18,558 bytes | 263 | start | 131.255–134.462 | 43.000–44.432 | 3.092× | 3.079× | 2.988× |
| 503 | 18,558 bytes | 263 | offset | 129.083–137.760 | 42.893–43.880 | 3.140× | 2.974× | 2.954× |

All 144 target cells reached **2.259–3.165×** pooled throughput. The lowest pooled control was 0.9564×. The lowest individual control median was 0.776×. Of 40,089 individual control medians, 2,075 fell below 0.95×. The minimum came from pass e, 18,558 bytes, `scan160263-all-leading-periods-offset` at 61 bits. That cell pooled to 1.0042×.

| Read mode | Prior control cells | Lowest pooled ratio vs. #218 | Workload at the minimum |
| --- | ---: | ---: | --- |
| Uncapped | 2055 | 0.966× | `fittinglatermissmiss257-all-leading-periods-offset`, 61 bits |
| 12,378 bytes | 1836 | 0.956× | `dual136257-all-leading-periods-start`, 63 bits |
| 18,558 bytes | 1836 | 0.961× | `positivemissearlymatch263-all-leading-periods-start`, 62 bits |

## Selection and exact proof

When one eight-row vote survives for each nominee and the two-row continuation cannot fit, the selector checks the later nominee against the four-difference aligned overlap budget. It switches to the earlier period only if the later nominee fails and the earlier period fits. Both-fit and neither-fit cases preserve the later nomination. The 506- and 508-row controls still run the continuation and select the earlier period when its vote alone continues.

The overlap comparison selects the candidate for retention. The seed and changed rows still require full arithmetic proof before either retained slot changes.

## Verification and limits

All 4,032 primary instrumented UBSan decisions agreed with affine replay at read caps of 0, 37, 12,378, and 18,558 bytes. The 1,728 paired selector probes covered the sole fit and both ties across all seeds and held periods. All 288 paired 506- and 508-row probes reached the two-row continuation and selected the intended period in both builds. Replay also covered 216 control decisions, 864 additional tie and rejected-hint decisions, and 18 partial-pipe cases.

Instrumentation checked unread bytes and retained state after rejected hints, both retained slots, one proof attempt per refill, and the 24,720-byte staging array. All four target sizes exercised both slots at the three timing caps and exercised overlapping unread bytes at caps of 0 and 18,558 bytes. Exact replay included malformed seed and tail rows, shorter recurrences, and truncated headers and bodies.

All 17,181 prior stream decisions and instrumented counters matched PR #218, including 432 seed observations from its 144 target cells. All 108 prior streams with seven retained replay differences continued to exercise that path.

All 53 repository and tracking-tool unit tests passed. The full uncapped UBSan replay suite passed across all three field widths. Run it with this command.

```sh
python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py \
    --read-ahead --sanitize --checks-only
```

Each pooled timing cell includes 21 paired seed observations from seven complete passes. All observations were retained. Treating each logged time as rounded to the nearest 0.001 µs puts the lowest pooled control at or above 0.956419× and the lowest target at or above 2.258707×. Individual pass medians varied substantially. The throughput estimates apply to the synthetic record sizes, field widths, and read caps tested here. The 506- and 508-row cases were exact controls. The standalone baseline was excluded from the acceptance pool.

## Next checkpoint

Test the case where three long periods pass corroboration, the earlier witness has one match, and the later witness matches the other two periods. Use 399-, 411-, 423-, and 435-row records with 257-, 260-, and 263-row candidates. Reserve periods 257 and 263 for the alternating retained templates. Require exactly one of the two later matches to meet the four-difference overlap budget. Verify that the earlier nomination remains in place when it fits or when the alternatives provide no unique fit. Predeclare 144 timing cells across record lengths, template orders, changed-row patterns, field widths, and read caps. Independently verify the fixture geometry and capture the PR #219 baseline before changing selection.
