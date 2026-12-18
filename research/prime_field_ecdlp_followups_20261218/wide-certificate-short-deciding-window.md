# Exact retention when the deciding window does not fit

For 320-, 321-, 322-, and 323-row records, both long periods pass the corroboration windows. The earlier witness uniquely nominates the intended period and the later witness uniquely nominates the rival. The deciding window fails its space guard. The intended period has four aligned row differences and the rival has more than four.

For overlap `m = rows - 263`, the earlier witness starts at `floor(3m/4)`, the deciding window at `floor(13m/16)`, and the later witness at `floor(7m/8)`. At 320–323 rows the four-row deciding window overlaps at least one of the witnesses. At 324 rows the three start rows are 45, 49, and 53, so the deciding window fits.

## Baseline and acceptance criteria

Independently verify 2,304 records and capture all 144 baseline timing cells against PR #215 before changing selection. Preserve both overlap ties, the 324-row boundary, exact arithmetic proof, both retained slots, one proof attempt per refill, and 24,720 staging bytes. The grid crosses both period orders, both changed-row patterns, 61–63-bit fields, and caps of 0, 12,378, and 18,558 bytes. Require 1.25× pooled target throughput and 0.95× per pooled prior control. The prior controls include all 144 short-overlap cells from PR #215.

## Baseline observations

All 2,304 target records matched both corroboration windows, both distinct nominations, the deciding-window guard, and exact overlap bounds. A further 576 records exercised the 324-row boundary. All streams passed affine replay. All 144 prior short-overlap fixture seeds produced identical rows to PR #215.

All 576 direct PR #215 probes selected the later rival below the boundary. All 144 boundary probes reached the deciding window and selected the intended period. The independent UBSan build matched affine replay on 2,160 decisions across all three caps.

Build the PR #215 verifier at `a587089` separately using the final reader from `compile_checks` with reciprocal division and membership, exceptional reciprocal checks, tangent caching, segment policy, streaming, and read-ahead. Use seeds 133–135 and this branch's fixtures. Cell medians pool the three seed medians from 15 groups of eight decisions with rotating reader order. Timing used CPU 2, GCC 14.2.0, and Python 3.12.14 on an Intel Xeon Platinum 8573C.

The 144 cell medians ranged from 42.432 to 64.932 µs per 16-record stream.

| Rows per record | Read cap | First period | Changed-row pattern | 61 bits, µs | 62 bits, µs | 63 bits, µs |
| --- | --- | ---: | --- | ---: | ---: | ---: |
| 320 | Uncapped | 257 | start | 43.611 | 51.421 | 45.027 |
| 320 | Uncapped | 257 | offset | 49.271 | 44.628 | 45.976 |
| 320 | Uncapped | 263 | start | 44.153 | 46.479 | 50.120 |
| 320 | Uncapped | 263 | offset | 44.407 | 44.064 | 45.123 |
| 320 | 12,378 bytes | 257 | start | 51.460 | 53.324 | 55.427 |
| 320 | 12,378 bytes | 257 | offset | 53.240 | 52.866 | 54.940 |
| 320 | 12,378 bytes | 263 | start | 59.143 | 52.356 | 51.372 |
| 320 | 12,378 bytes | 263 | offset | 51.856 | 53.510 | 52.347 |
| 320 | 18,558 bytes | 257 | start | 46.609 | 47.398 | 46.719 |
| 320 | 18,558 bytes | 257 | offset | 53.934 | 46.755 | 47.107 |
| 320 | 18,558 bytes | 263 | start | 47.470 | 45.973 | 48.543 |
| 320 | 18,558 bytes | 263 | offset | 45.643 | 47.409 | 48.381 |
| 321 | Uncapped | 257 | start | 45.692 | 45.296 | 46.202 |
| 321 | Uncapped | 257 | offset | 52.143 | 46.121 | 44.943 |
| 321 | Uncapped | 263 | start | 50.080 | 50.033 | 44.264 |
| 321 | Uncapped | 263 | offset | 43.576 | 46.300 | 44.849 |
| 321 | 12,378 bytes | 257 | start | 53.636 | 51.936 | 51.006 |
| 321 | 12,378 bytes | 257 | offset | 51.135 | 55.560 | 52.361 |
| 321 | 12,378 bytes | 263 | start | 53.821 | 64.932 | 52.488 |
| 321 | 12,378 bytes | 263 | offset | 52.324 | 51.636 | 54.892 |
| 321 | 18,558 bytes | 257 | start | 46.678 | 47.701 | 46.016 |
| 321 | 18,558 bytes | 257 | offset | 47.424 | 47.264 | 47.011 |
| 321 | 18,558 bytes | 263 | start | 46.687 | 55.710 | 47.031 |
| 321 | 18,558 bytes | 263 | offset | 46.278 | 46.617 | 46.675 |
| 322 | Uncapped | 257 | start | 46.022 | 44.115 | 45.423 |
| 322 | Uncapped | 257 | offset | 44.504 | 49.419 | 48.130 |
| 322 | Uncapped | 263 | start | 45.288 | 45.247 | 42.432 |
| 322 | Uncapped | 263 | offset | 45.394 | 46.319 | 48.245 |
| 322 | 12,378 bytes | 257 | start | 51.976 | 53.075 | 54.255 |
| 322 | 12,378 bytes | 257 | offset | 52.055 | 53.739 | 52.380 |
| 322 | 12,378 bytes | 263 | start | 58.177 | 56.601 | 53.469 |
| 322 | 12,378 bytes | 263 | offset | 51.733 | 51.463 | 60.242 |
| 322 | 18,558 bytes | 257 | start | 45.597 | 46.998 | 48.249 |
| 322 | 18,558 bytes | 257 | offset | 46.955 | 47.701 | 46.381 |
| 322 | 18,558 bytes | 263 | start | 48.531 | 47.349 | 46.871 |
| 322 | 18,558 bytes | 263 | offset | 48.102 | 46.795 | 47.814 |
| 323 | Uncapped | 257 | start | 45.380 | 45.726 | 45.230 |
| 323 | Uncapped | 257 | offset | 44.817 | 44.448 | 44.761 |
| 323 | Uncapped | 263 | start | 45.527 | 50.506 | 44.578 |
| 323 | Uncapped | 263 | offset | 45.159 | 51.303 | 46.313 |
| 323 | 12,378 bytes | 257 | start | 57.819 | 52.953 | 52.953 |
| 323 | 12,378 bytes | 257 | offset | 53.732 | 50.175 | 52.148 |
| 323 | 12,378 bytes | 263 | start | 53.182 | 53.393 | 52.171 |
| 323 | 12,378 bytes | 263 | offset | 53.296 | 52.539 | 51.135 |
| 323 | 18,558 bytes | 257 | start | 55.653 | 46.230 | 48.317 |
| 323 | 18,558 bytes | 257 | offset | 47.482 | 48.513 | 46.800 |
| 323 | 18,558 bytes | 263 | start | 54.975 | 50.602 | 46.717 |
| 323 | 18,558 bytes | 263 | offset | 47.457 | 47.478 | 47.279 |

## Matched verification results

Each observation alternated the two readers within 15 groups of 24 decisions. The builds used the same flags, fixtures, warm files, and CPU within a pass. Encoded fixtures were reused across read modes in each pass. Fresh processes varied library load order across passes. Pass a ran on CPU 1. Pass b ran on CPU 1. Pass c ran on CPU 3. Pass d ran on CPU 2. Pass e ran on CPU 2. Pass f ran on CPU 3. Pass g ran on CPU 1. The five-vCPU host had a four-CPU cgroup budget, and the exact suites ran on CPU 0. The 12,378 bytes, 18,558 bytes pool adds two complete cap-specific passes on CPUs 2 and 3, with all seven original sweeps included. The pooled ratio is the median of the baseline-to-candidate ratios across three seeds and all complete passes for that cap. Timing includes opening the file, hashing, membership, reads, framing, and replay. GCC 14.2.0 and Python 3.12.14 ran on an x86-64 KVM guest with an Intel Xeon Platinum 8573C.

Use the final reader returned by `compile_checks` with the same flags as the independent baseline. Build the verifier and bindings from `a587089` separately and use this branch's fixtures for both builds. At the capped settings the prior controls are the interleaved and paired schedules, cold and same-period templates, and the crowded-anchor, repeated-row, pair, six-row, neighbor, later-separator, overlapping-period, tied-later-window, masked-witness, misleading-first-witness, misleading-later-witness, unresolved-third-window, moving-witness, misleading-scan, short-window-majority, tied-eight-row, tied-ten-row, empty-eight-row, empty-ten-row, sole-rival ten-row, one- or two-vote eight-row deficit, the one-, two-, and three-vote four-row deficit cases, the split four-row votes, the neutral four-row patterns, the positive four-row patterns, the shared later-witness patterns, the misleading intervening-witness patterns, the shared earlier and later witness patterns, the misleading sole later-witness patterns, the overlooked fitting later-witness patterns, the misleading later-rival intervening-window patterns, the agreeing-rival patterns, and the short-overlap patterns. The uncapped grid uses all earlier workloads.

| Rows per record | Read mode | First period | Changed-row pattern | #215, µs | Bounded overlap filter, µs | 61-bit ratio | 62-bit ratio | 63-bit ratio |
| --- | --- | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 320 | Uncapped | 257 | start | 85.492–87.512 | 46.859–48.244 | 1.804× | 1.809× | 1.826× |
| 320 | Uncapped | 257 | offset | 84.857–86.260 | 46.934–49.047 | 1.811× | 1.795× | 1.779× |
| 320 | Uncapped | 263 | start | 84.222–86.573 | 46.860–47.991 | 1.826× | 1.821× | 1.808× |
| 320 | Uncapped | 263 | offset | 84.962–86.436 | 47.333–48.013 | 1.784× | 1.840× | 1.780× |
| 321 | Uncapped | 257 | start | 83.032–86.836 | 46.941–49.181 | 1.805× | 1.788× | 1.787× |
| 321 | Uncapped | 257 | offset | 85.427–87.578 | 47.351–47.719 | 1.833× | 1.820× | 1.786× |
| 321 | Uncapped | 263 | start | 84.485–85.735 | 46.585–47.614 | 1.889× | 1.806× | 1.774× |
| 321 | Uncapped | 263 | offset | 84.667–87.386 | 47.815–48.435 | 1.786× | 1.794× | 1.777× |
| 322 | Uncapped | 257 | start | 84.600–86.665 | 46.579–47.415 | 1.783× | 1.791× | 1.821× |
| 322 | Uncapped | 257 | offset | 82.521–85.499 | 45.951–48.202 | 1.795× | 1.793× | 1.787× |
| 322 | Uncapped | 263 | start | 84.680–86.879 | 46.878–48.316 | 1.778× | 1.805× | 1.809× |
| 322 | Uncapped | 263 | offset | 84.633–87.079 | 47.104–48.491 | 1.803× | 1.784× | 1.781× |
| 323 | Uncapped | 257 | start | 83.964–85.986 | 47.124–48.066 | 1.831× | 1.794× | 1.781× |
| 323 | Uncapped | 257 | offset | 85.628–87.798 | 47.249–48.742 | 1.811× | 1.848× | 1.807× |
| 323 | Uncapped | 263 | start | 84.332–86.516 | 48.023–50.016 | 1.801× | 1.750× | 1.794× |
| 323 | Uncapped | 263 | offset | 84.672–86.151 | 47.169–49.332 | 1.799× | 1.788× | 1.795× |
| 320 | 12,378 bytes | 257 | start | 101.420–102.707 | 39.413–40.415 | 2.575× | 2.542× | 2.552× |
| 320 | 12,378 bytes | 257 | offset | 100.118–102.799 | 38.999–39.628 | 2.597× | 2.591× | 2.539× |
| 320 | 12,378 bytes | 263 | start | 101.031–104.951 | 39.784–40.529 | 2.574× | 2.558× | 2.560× |
| 320 | 12,378 bytes | 263 | offset | 101.178–101.481 | 39.573–40.643 | 2.545× | 2.507× | 2.561× |
| 321 | 12,378 bytes | 257 | start | 100.721–106.715 | 39.106–40.239 | 2.617× | 2.582× | 2.588× |
| 321 | 12,378 bytes | 257 | offset | 101.470–102.914 | 40.098–40.551 | 2.561× | 2.546× | 2.537× |
| 321 | 12,378 bytes | 263 | start | 100.870–104.016 | 38.735–39.739 | 2.554× | 2.618× | 2.596× |
| 321 | 12,378 bytes | 263 | offset | 101.440–103.523 | 39.201–39.910 | 2.559× | 2.595× | 2.603× |
| 322 | 12,378 bytes | 257 | start | 100.581–101.058 | 39.335–40.036 | 2.540× | 2.517× | 2.543× |
| 322 | 12,378 bytes | 257 | offset | 98.201–102.105 | 39.765–41.557 | 2.584× | 2.520× | 2.527× |
| 322 | 12,378 bytes | 263 | start | 100.077–102.339 | 38.704–40.178 | 2.584× | 2.565× | 2.548× |
| 322 | 12,378 bytes | 263 | offset | 100.850–103.633 | 39.860–40.152 | 2.637× | 2.561× | 2.523× |
| 323 | 12,378 bytes | 257 | start | 100.133–103.517 | 39.470–40.244 | 2.584× | 2.584× | 2.550× |
| 323 | 12,378 bytes | 257 | offset | 98.508–102.438 | 39.509–40.562 | 2.544× | 2.568× | 2.549× |
| 323 | 12,378 bytes | 263 | start | 99.551–104.285 | 38.832–40.269 | 2.571× | 2.602× | 2.585× |
| 323 | 12,378 bytes | 263 | offset | 101.166–105.211 | 39.831–40.042 | 2.614× | 2.593× | 2.515× |
| 320 | 18,558 bytes | 257 | start | 89.977–92.430 | 40.346–40.849 | 2.240× | 2.207× | 2.242× |
| 320 | 18,558 bytes | 257 | offset | 89.734–90.483 | 40.085–41.148 | 2.218× | 2.159× | 2.180× |
| 320 | 18,558 bytes | 263 | start | 89.531–91.710 | 40.803–41.848 | 2.222× | 2.187× | 2.214× |
| 320 | 18,558 bytes | 263 | offset | 89.536–91.576 | 40.850–41.583 | 2.198× | 2.234× | 2.169× |
| 321 | 18,558 bytes | 257 | start | 90.584–92.039 | 40.138–42.177 | 2.251× | 2.209× | 2.181× |
| 321 | 18,558 bytes | 257 | offset | 89.655–90.689 | 40.732–41.238 | 2.209× | 2.231× | 2.209× |
| 321 | 18,558 bytes | 263 | start | 88.793–91.331 | 40.316–41.008 | 2.234× | 2.235× | 2.220× |
| 321 | 18,558 bytes | 263 | offset | 89.960–91.474 | 40.732–41.069 | 2.209× | 2.234× | 2.158× |
| 322 | 18,558 bytes | 257 | start | 90.930–91.328 | 40.363–41.231 | 2.226× | 2.252× | 2.216× |
| 322 | 18,558 bytes | 257 | offset | 90.242–92.120 | 40.061–41.176 | 2.204× | 2.232× | 2.228× |
| 322 | 18,558 bytes | 263 | start | 91.819–94.240 | 41.265–41.505 | 2.256× | 2.201× | 2.170× |
| 322 | 18,558 bytes | 263 | offset | 89.853–91.694 | 41.456–41.689 | 2.203× | 2.205× | 2.196× |
| 323 | 18,558 bytes | 257 | start | 89.092–94.027 | 40.807–42.233 | 2.199× | 2.246× | 2.177× |
| 323 | 18,558 bytes | 257 | offset | 87.877–92.674 | 40.290–41.959 | 2.251× | 2.231× | 2.155× |
| 323 | 18,558 bytes | 263 | start | 88.899–92.493 | 41.071–42.140 | 2.249× | 2.211× | 2.173× |
| 323 | 18,558 bytes | 263 | offset | 90.042–92.331 | 40.275–42.313 | 2.205× | 2.197× | 2.219× |

All 144 target cells reached **1.750–2.637×** pooled throughput. The lowest of 5,295 pooled prior controls was 0.957649×. The lowest individual control median was 0.559×. Of 43,833 individual control medians, 3,334 fell below 0.95×. The minimum came from pass b, 18,558 bytes, `share136257-all-leading-periods-start` at 62 bits. That cell pooled to 1.0010×.

After seven sweeps, one 12,378-byte control measured 0.950020×. With timings rounded to 0.001 µs, its possible pooled ratio was 0.949997×–0.950042×. One 18,558-byte control measured 0.949920×. Each cap received two more complete sweeps, and each pool retained its original seven sweeps. The two controls finished at 0.962838× and 0.957649×, respectively. To bound rounding, lower each baseline timing by 0.0005 µs and raise each candidate timing by the same amount before recomputing the pooled ratios. The lowest such control bound was 0.957626×, and the lowest target bound was 1.750097×.

| Read mode | Prior control cells | Lowest pooled ratio vs. #215 | Workload at the minimum |
| --- | ---: | ---: | --- |
| Uncapped | 1,911 | 0.964× | `pair263-all-leading-periods-start`, 63 bits |
| 12,378 bytes | 1,692 | 0.962× | `positiveearlymissearly263-all-leading-periods-start`, 63 bits |
| 18,558 bytes | 1,692 | 0.958× | `neutralmatchmatchmatch257-all-leading-periods-start`, 61 bits |

## Selection and exact proof

When the deciding window cannot fit between distinct witnesses, the selector tries the later nominee against the four-change aligned overlap budget. If it fails and the earlier nominee fits, the selector chooses the earlier period. Both-fit and neither-fit cases retain the later nomination. The 324-row control still reaches the deciding window and preserves its selection.

The overlap check compares exact aligned rows. The full seed and changed rows still require arithmetic verification before retention.

## Verification and limits

All 4,032 instrumented UBSan target decisions agreed with affine replay at read caps of 0, 37, 12,378, and 18,558 bytes. The 1,728 paired direct probes covered the sole fit and both ties across all seeds and held periods. All 144 paired 324-row probes reached the deciding window and chose the intended period in both builds.

Instrumentation checked rejected hints with stream state preserved, shorter recurrences, both retained slots, one proof attempt per refill, the 24,720-byte staging array, and 18 partial-pipe cases. All four target sizes exercised overlapping unread bytes in the uncapped mode and both retained slots at each of the three timing caps.

All 15,885 prior stream decisions and instrumented counters matched PR #215. All 108 prior streams with seven retained replay differences continued to exercise that path. All 53 repository and tracking-tool unit tests passed.

The full uncapped UBSan replay suite passed. Run it with this command.

```sh
python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py \
    --read-ahead --sanitize --checks-only
```

Timings describe synthetic 320–323-row records at the tested caps and field widths. The 324-row case was an exact control. Ratios compare the same fixtures within each matched sweep. The target-only pilot used fewer repetitions and was excluded from the acceptance pool.

## Next checkpoint

Construct 471-, 472-, 473-, and 475-row streams where the two witnesses nominate distinct periods and both intervening windows match both periods. Verify that the three-window scan cannot fit before the extra window. The 474- and 476-row controls should reach the scan. Capture the PR #216 baseline before changing selection.
