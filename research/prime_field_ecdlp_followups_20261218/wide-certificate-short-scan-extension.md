# Exact retention when the scan extension does not fit

The earlier witness nominates the intended period and the later witness nominates the rival. Both periods match the two intervening windows. Of the three fallback scan windows, the first two match only the rival and the last matches only the intended period. The intended period has exactly four aligned differences. The rival exceeds that budget.

For overlap `m = rows - 263`, the last scan window starts at `floor(m/2) + 36` and the extra window starts at `floor(11m/16)`. The gap is 4, 5, 6, or 7 rows at 474, 480, 486, or 490 record rows. The four-row scan fits at each length and the eight-row extension cannot run. At 496 and 498 rows the gap is eight rows. In these two controls, only the last vote survives extension, which selects the intended period.

## Baseline and acceptance criteria

Independently verify 2,304 target records and capture 144 baseline timing cells against PR #217 before changing selection. Cross both period orders, both changed-row patterns, 61–63-bit fields, and caps of 0, 12,378, and 18,558 bytes. Preserve the later nomination on both overlap ties and the result of the 496- and 498-row extension controls. Require full arithmetic proof, both retained slots, one proof attempt per refill, and 24,720 staging bytes. Check malformed rows, rejected hints, shorter recurrences, unread bytes, and partial reads with affine replay and UBSan. Require 1.25× pooled target throughput and 0.95× per pooled prior control, including all 144 PR #217 target cells.

## Baseline observations

All 2,304 target records passed both corroboration windows, returned distinct witness nominations, matched both intervening windows, and produced the expected two-to-one scan vote. The extension guard applied to every target record, and only the intended period met the exact overlap budget. A further 1,152 records exercised the 496- and 498-row extension controls. All streams passed affine replay.

All 576 direct PR #217 probes selected the later rival when the extension did not fit. All 288 control probes reached the eight-row extension and selected the intended period. The independent UBSan build matched affine replay on 2,160 decisions across all three caps. All 576 prior fixture batches from the three short-window families produced identical rows to PR #217.

Build the PR #217 verifier at `f8655353dddd224685ad7e26ba19c6a9c8e8c0af` separately using the final reader from `compile_checks` with reciprocal division and membership, exceptional reciprocal checks, tangent caching, segment policy, streaming, and read-ahead. Use seeds 133–135 and this branch's fixtures. Cell medians pool the three seed medians from 15 groups of eight decisions with rotating reader order. Timing used CPU 2, GCC 14.2.0, and Python 3.12.14 on an Intel Xeon Platinum 8573C.

The 144 cell medians ranged from 58.577 to 98.147 µs per 16-record stream. These standalone baseline times establish the checkpoint. Evaluate the throughput gates with fresh paired baseline and candidate timings.

| Rows per record | Read cap | First period | Changed-row pattern | 61 bits, µs | 62 bits, µs | 63 bits, µs |
| --- | --- | ---: | --- | ---: | ---: | ---: |
| 474 | Uncapped | 257 | start | 70.694 | 64.199 | 65.833 |
| 474 | Uncapped | 257 | offset | 65.910 | 58.577 | 64.172 |
| 474 | Uncapped | 263 | start | 67.704 | 65.358 | 62.638 |
| 474 | Uncapped | 263 | offset | 61.783 | 64.243 | 64.289 |
| 474 | 12,378 bytes | 257 | start | 67.601 | 67.630 | 83.303 |
| 474 | 12,378 bytes | 257 | offset | 75.721 | 67.565 | 70.970 |
| 474 | 12,378 bytes | 263 | start | 82.718 | 66.254 | 72.610 |
| 474 | 12,378 bytes | 263 | offset | 70.281 | 67.138 | 74.726 |
| 474 | 18,558 bytes | 257 | start | 69.076 | 67.049 | 69.799 |
| 474 | 18,558 bytes | 257 | offset | 69.218 | 63.844 | 70.743 |
| 474 | 18,558 bytes | 263 | start | 66.500 | 64.245 | 69.604 |
| 474 | 18,558 bytes | 263 | offset | 66.705 | 67.050 | 67.777 |
| 480 | Uncapped | 257 | start | 66.280 | 59.566 | 63.656 |
| 480 | Uncapped | 257 | offset | 65.075 | 68.456 | 66.816 |
| 480 | Uncapped | 263 | start | 69.359 | 98.147 | 62.591 |
| 480 | Uncapped | 263 | offset | 62.114 | 61.391 | 60.039 |
| 480 | 12,378 bytes | 257 | start | 75.057 | 72.573 | 70.238 |
| 480 | 12,378 bytes | 257 | offset | 73.798 | 73.628 | 70.280 |
| 480 | 12,378 bytes | 263 | start | 73.455 | 93.633 | 71.656 |
| 480 | 12,378 bytes | 263 | offset | 65.330 | 66.972 | 65.475 |
| 480 | 18,558 bytes | 257 | start | 77.997 | 64.664 | 71.204 |
| 480 | 18,558 bytes | 257 | offset | 74.882 | 69.339 | 65.056 |
| 480 | 18,558 bytes | 263 | start | 65.497 | 78.838 | 68.610 |
| 480 | 18,558 bytes | 263 | offset | 69.408 | 65.040 | 64.211 |
| 486 | Uncapped | 257 | start | 63.764 | 64.264 | 69.877 |
| 486 | Uncapped | 257 | offset | 67.239 | 63.178 | 67.852 |
| 486 | Uncapped | 263 | start | 60.868 | 68.160 | 70.804 |
| 486 | Uncapped | 263 | offset | 61.858 | 60.529 | 64.852 |
| 486 | 12,378 bytes | 257 | start | 73.538 | 68.278 | 67.142 |
| 486 | 12,378 bytes | 257 | offset | 76.343 | 72.053 | 70.863 |
| 486 | 12,378 bytes | 263 | start | 66.010 | 73.551 | 71.797 |
| 486 | 12,378 bytes | 263 | offset | 65.605 | 71.972 | 70.427 |
| 486 | 18,558 bytes | 257 | start | 74.788 | 69.861 | 76.634 |
| 486 | 18,558 bytes | 257 | offset | 70.920 | 71.932 | 69.274 |
| 486 | 18,558 bytes | 263 | start | 77.515 | 74.875 | 66.246 |
| 486 | 18,558 bytes | 263 | offset | 65.954 | 65.905 | 69.997 |
| 490 | Uncapped | 257 | start | 68.989 | 71.761 | 67.213 |
| 490 | Uncapped | 257 | offset | 67.048 | 68.149 | 66.214 |
| 490 | Uncapped | 263 | start | 70.814 | 69.258 | 70.172 |
| 490 | Uncapped | 263 | offset | 60.909 | 63.565 | 61.260 |
| 490 | 12,378 bytes | 257 | start | 74.933 | 74.756 | 68.242 |
| 490 | 12,378 bytes | 257 | offset | 72.645 | 72.520 | 70.304 |
| 490 | 12,378 bytes | 263 | start | 69.149 | 89.825 | 71.684 |
| 490 | 12,378 bytes | 263 | offset | 71.893 | 73.245 | 71.876 |
| 490 | 18,558 bytes | 257 | start | 70.724 | 68.683 | 80.927 |
| 490 | 18,558 bytes | 257 | offset | 70.819 | 70.995 | 70.132 |
| 490 | 18,558 bytes | 263 | start | 68.438 | 69.829 | 70.979 |
| 490 | 18,558 bytes | 263 | offset | 68.023 | 70.721 | 71.641 |

## Matched verification results

Each observation alternated the two readers within 15 groups of 24 decisions. The builds used the same flags, fixtures, warm files, and CPU within a pass. Encoded fixtures were reused across read modes in each pass. Fresh processes varied library load order across passes. Pass a ran on CPU 1. Pass b ran on CPU 1. Pass c ran on CPU 3. Pass d ran on CPU 2. Pass e ran on CPU 2. Pass f ran on CPU 3. Pass g ran on CPU 1. The five-vCPU host had a four-CPU cgroup budget, and the exact suites ran on CPU 0. The pooled ratio is the median of the baseline-to-candidate ratios across three seeds and all complete passes for that cap. Timing includes opening the file, hashing, membership, reads, framing, and replay. GCC 14.2.0 and Python 3.12.14 ran on an x86-64 KVM guest with an Intel Xeon Platinum 8573C.

Use the final reader returned by `compile_checks` with the same flags as the independent baseline. Build the verifier and bindings from `f865535` separately and use this branch's fixtures for both builds. At the capped settings the prior controls are the interleaved and paired schedules, cold and same-period templates, and the crowded-anchor, repeated-row, pair, six-row, neighbor, later-separator, overlapping-period, tied-later-window, masked-witness, misleading-first-witness, misleading-later-witness, unresolved-third-window, moving-witness, misleading-scan, short-window-majority, tied-eight-row, tied-ten-row, empty-eight-row, empty-ten-row, sole-rival ten-row, one- or two-vote eight-row deficit, the one-, two-, and three-vote four-row deficit cases, the split four-row votes, the neutral four-row patterns, the positive four-row patterns, the shared later-witness patterns, the misleading intervening-witness patterns, the shared earlier and later witness patterns, the misleading sole later-witness patterns, the overlooked fitting later-witness patterns, the misleading later-rival intervening-window patterns, the agreeing-rival patterns, the short-overlap patterns, the short deciding-window patterns, and the short fallback-scan patterns. The uncapped grid uses all earlier workloads.

| Rows per record | Read mode | First period | Changed-row pattern | #217, µs | Bounded overlap filter, µs | 61-bit ratio | 62-bit ratio | 63-bit ratio |
| --- | --- | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 474 | Uncapped | 257 | start | 111.146–115.859 | 48.825–52.451 | 2.301× | 2.259× | 2.266× |
| 474 | Uncapped | 257 | offset | 112.468–116.417 | 49.272–52.182 | 2.271× | 2.242× | 2.268× |
| 474 | Uncapped | 263 | start | 113.016–117.117 | 49.233–51.074 | 2.286× | 2.292× | 2.286× |
| 474 | Uncapped | 263 | offset | 113.155–114.202 | 50.092–50.733 | 2.255× | 2.301× | 2.263× |
| 480 | Uncapped | 257 | start | 113.765–114.424 | 50.146–51.330 | 2.265× | 2.278× | 2.298× |
| 480 | Uncapped | 257 | offset | 111.924–114.413 | 49.058–50.209 | 2.269× | 2.281× | 2.260× |
| 480 | Uncapped | 263 | start | 113.098–113.435 | 49.943–50.985 | 2.274× | 2.272× | 2.258× |
| 480 | Uncapped | 263 | offset | 112.984–119.014 | 49.156–52.486 | 2.287× | 2.270× | 2.283× |
| 486 | Uncapped | 257 | start | 115.256–115.903 | 49.538–50.351 | 2.288× | 2.291× | 2.318× |
| 486 | Uncapped | 257 | offset | 115.092–115.341 | 50.031–51.251 | 2.291× | 2.315× | 2.290× |
| 486 | Uncapped | 263 | start | 115.044–117.895 | 50.127–50.967 | 2.285× | 2.290× | 2.328× |
| 486 | Uncapped | 263 | offset | 113.791–117.074 | 49.425–51.718 | 2.298× | 2.272× | 2.270× |
| 490 | Uncapped | 257 | start | 116.233–116.814 | 50.090–50.793 | 2.287× | 2.321× | 2.295× |
| 490 | Uncapped | 257 | offset | 116.492–117.457 | 50.236–50.769 | 2.290× | 2.306× | 2.283× |
| 490 | Uncapped | 263 | start | 115.039–119.031 | 50.220–51.569 | 2.330× | 2.281× | 2.317× |
| 490 | Uncapped | 263 | offset | 115.338–115.605 | 49.890–51.576 | 2.299× | 2.299× | 2.280× |
| 474 | 12,378 bytes | 257 | start | 125.686–129.305 | 42.448–43.237 | 2.988× | 3.049× | 3.049× |
| 474 | 12,378 bytes | 257 | offset | 125.677–127.686 | 41.940–42.772 | 3.007× | 3.037× | 3.016× |
| 474 | 12,378 bytes | 263 | start | 125.778–132.806 | 42.140–43.563 | 3.044× | 3.034× | 2.984× |
| 474 | 12,378 bytes | 263 | offset | 125.556–127.577 | 41.416–42.527 | 3.004× | 3.019× | 3.000× |
| 480 | 12,378 bytes | 257 | start | 126.498–127.856 | 41.345–42.556 | 2.991× | 3.051× | 3.012× |
| 480 | 12,378 bytes | 257 | offset | 127.108–127.886 | 42.450–43.373 | 3.021× | 2.965× | 3.033× |
| 480 | 12,378 bytes | 263 | start | 122.872–126.927 | 41.716–42.624 | 2.986× | 3.024× | 3.001× |
| 480 | 12,378 bytes | 263 | offset | 126.444–128.957 | 42.197–42.978 | 3.055× | 3.020× | 2.939× |
| 486 | 12,378 bytes | 257 | start | 128.717–132.183 | 42.494–43.691 | 2.977× | 3.054× | 3.009× |
| 486 | 12,378 bytes | 257 | offset | 125.939–127.759 | 42.460–42.648 | 3.001× | 2.994× | 3.022× |
| 486 | 12,378 bytes | 263 | start | 128.720–130.362 | 42.548–44.139 | 3.026× | 3.047× | 2.982× |
| 486 | 12,378 bytes | 263 | offset | 128.049–129.602 | 41.606–43.156 | 3.019× | 3.041× | 3.059× |
| 490 | 12,378 bytes | 257 | start | 127.714–131.369 | 42.188–42.510 | 3.095× | 3.038× | 3.049× |
| 490 | 12,378 bytes | 257 | offset | 126.924–132.064 | 42.954–43.470 | 3.014× | 3.036× | 3.031× |
| 490 | 12,378 bytes | 263 | start | 128.609–130.018 | 42.224–43.221 | 3.007× | 3.043× | 3.018× |
| 490 | 12,378 bytes | 263 | offset | 128.209–129.810 | 42.918–43.612 | 3.021× | 3.079× | 2.976× |
| 474 | 18,558 bytes | 257 | start | 120.137–122.829 | 40.472–42.818 | 2.966× | 2.898× | 3.004× |
| 474 | 18,558 bytes | 257 | offset | 120.568–122.374 | 40.329–43.048 | 2.930× | 2.893× | 2.961× |
| 474 | 18,558 bytes | 263 | start | 121.594–122.726 | 40.130–42.119 | 2.946× | 2.896× | 2.997× |
| 474 | 18,558 bytes | 263 | offset | 121.977–123.485 | 40.693–42.308 | 2.929× | 2.962× | 2.951× |
| 480 | 18,558 bytes | 257 | start | 121.901–124.796 | 40.699–41.470 | 3.025× | 3.011× | 2.978× |
| 480 | 18,558 bytes | 257 | offset | 120.759–122.940 | 40.585–42.387 | 3.007× | 2.937× | 2.966× |
| 480 | 18,558 bytes | 263 | start | 120.276–124.252 | 40.610–42.226 | 2.987× | 2.967× | 3.014× |
| 480 | 18,558 bytes | 263 | offset | 121.357–124.173 | 40.688–42.050 | 2.954× | 2.977× | 2.958× |
| 486 | 18,558 bytes | 257 | start | 123.094–125.772 | 39.869–41.896 | 3.031× | 2.993× | 3.017× |
| 486 | 18,558 bytes | 257 | offset | 122.403–124.172 | 40.862–42.142 | 2.983× | 2.996× | 2.996× |
| 486 | 18,558 bytes | 263 | start | 120.322–125.793 | 39.937–41.640 | 3.031× | 2.977× | 3.011× |
| 486 | 18,558 bytes | 263 | offset | 121.795–124.616 | 40.517–41.477 | 2.988× | 3.015× | 3.001× |
| 490 | 18,558 bytes | 257 | start | 123.165–125.578 | 41.117–42.292 | 3.066× | 2.962× | 3.018× |
| 490 | 18,558 bytes | 257 | offset | 123.813–128.371 | 41.361–43.280 | 2.965× | 3.002× | 2.953× |
| 490 | 18,558 bytes | 263 | start | 122.907–127.278 | 41.642–42.140 | 3.006× | 2.934× | 2.991× |
| 490 | 18,558 bytes | 263 | offset | 123.418–125.389 | 40.408–42.343 | 2.982× | 2.987× | 3.017× |

All 144 target cells reached **2.242–3.095×** pooled throughput. The lowest pooled control was 0.9639×. The lowest individual control median was 0.615×. Of 39,081 individual control medians, 1,549 fell below 0.95×. The minimum came from pass a, 18,558 bytes, `scan136263-all-leading-periods-start` at 62 bits. That cell pooled to 0.9900×.

| Read mode | Prior control cells | Lowest pooled ratio vs. #217 | Workload at the minimum |
| --- | ---: | ---: | --- |
| Uncapped | 2007 | 0.972× | `neutralmatchmatchmiss263-all-leading-periods-offset`, 62 bits |
| 12,378 bytes | 1788 | 0.964× | `clean136263-all-leading-periods-offset`, 63 bits |
| 18,558 bytes | 1788 | 0.971× | `dual160257-all-leading-periods-start`, 61 bits |

## Selection and exact proof

When a two-to-one vote favors the later period and the eight-row extension cannot fit, the selector checks the later nominee against the four-difference aligned overlap budget. It switches to the earlier period only if the later nominee fails and the earlier period fits. Both-fit and neither-fit cases preserve the later nomination. The 496- and 498-row controls still run the extension and select the earlier period when its vote alone survives.

The overlap comparison selects the candidate for retention. The seed and changed rows still require full arithmetic proof before either retained slot changes.

## Verification and limits

All 4,032 primary instrumented UBSan decisions agreed with affine replay at read caps of 0, 37, 12,378, and 18,558 bytes. The 1,728 paired selector probes covered the sole fit and both ties across all seeds and held periods. All 288 paired 496- and 498-row probes reached the eight-row extension and selected the intended period in both builds. Replay also covered 216 control decisions, 864 additional tie and rejected-hint decisions, and 18 partial-pipe cases.

Instrumentation checked unread bytes and retained state after rejected hints, both retained slots, one proof attempt per refill, and the 24,720-byte staging array. All four target sizes exercised both slots at the three timing caps and exercised overlapping unread bytes at caps of 0 and 18,558 bytes. Exact replay included malformed seed and tail rows, shorter recurrences, and truncated headers and bodies.

All 16,749 prior stream decisions and instrumented counters matched PR #217, including 432 seed observations from its 144 target cells. All 108 prior streams with seven retained replay differences continued to exercise that path.

All 53 repository and tracking-tool unit tests passed. The full uncapped UBSan replay suite passed across all three field widths. Run it with this command.

```sh
python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py \
    --read-ahead --sanitize --checks-only
```

Each pooled timing cell includes 21 paired seed observations from seven complete passes. All observations were retained. Treating each logged time as rounded to the nearest 0.001 µs puts the lowest pooled control at or above 0.963887× and the lowest target at or above 2.242020×. Individual pass medians varied substantially. The throughput estimates apply to the synthetic record sizes, field widths, and read caps tested here. The 496- and 498-row cases were exact controls. The standalone baseline was excluded from the acceptance pool.

## Next checkpoint

Construct 496-, 498-, 502-, and 503-row streams with distinct witness nominations, shared matches at both intervening windows, and three exclusive scan votes split two-to-one for the later rival. Require exactly one vote from each nominee to survive the eight-row extension. The last scan window has 8, 8, 9, and 9 rows before the extra window, leaving insufficient room for the two-row continuation. Only the earlier intended period must meet the four-difference overlap budget. Use 506- and 508-row controls, where the continuation fits exactly. Independently verify 2,304 records across both period orders, both changed-row patterns, and 61–63-bit fields. Capture the 144-cell PR #218 baseline at the three read caps before changing selection.
