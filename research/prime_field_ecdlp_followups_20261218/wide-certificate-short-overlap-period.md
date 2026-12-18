# Exact retention when a short overlap leaves no later witness

For 307-, 311-, 315-, and 319-row records, both long periods survive the corroboration windows and the earlier witness uniquely nominates the rival. The later witness fails the space guard. The intended period has four exact overlap differences and the rival has more than four.

Let `m` be the overlap after subtracting the maximum period of 263. The later witness starts at `floor(7m/8)` and requires eight remaining rows. The guard skips it when `ceil(m/8) < 8`, which holds through 319 record rows. The 320-row boundary is a check-only control.

## Baseline and acceptance criteria

Independently verify 2,304 records and 144 baseline timing cells against PR #214 before changing selection. Use both period orders, both changed-row patterns, 61–63-bit fields, and read caps of 0, 12,378, and 18,558 bytes. Preserve both tie outcomes, exact arithmetic proof, both retained slots, one proof attempt per refill, and 24,720 staging bytes. Require 1.25× pooled target throughput and 0.95× per pooled prior control. The prior controls include all 144 agreeing-rival cells from PR #214.

## Baseline observations

All 2,304 target records matched both corroboration windows, the unique earlier rival nomination, the later-witness guard, and exact overlap bounds. A further 576 records exercised the 320-row boundary. All streams passed affine replay.

All 576 direct PR #214 probes selected the earlier rival below the boundary. All 144 boundary probes admitted the later witness and selected the intended period. The independent UBSan build matched affine replay on 2,160 decisions across all three caps.

Build the PR #214 verifier at `8285c93` separately using the final reader from `compile_checks` with reciprocal division and membership, exceptional reciprocal checks, tangent caching, segment policy, streaming, and read-ahead. Use seeds 133–135 and this branch's fixtures. Cell medians pool the three seed medians from 15 groups of eight decisions with rotating reader order. Timing used CPU 2, GCC 14.2.0, and Python 3.12.14 on an Intel Xeon Platinum 8573C.

The 144 cell medians ranged from 42.916 to 59.256 µs per 16-record stream.

| Rows per record | Read cap | First period | Changed-row pattern | 61 bits, µs | 62 bits, µs | 63 bits, µs |
| --- | --- | ---: | --- | ---: | ---: | ---: |
| 307 | Uncapped | 257 | start | 43.794 | 43.978 | 43.917 |
| 307 | Uncapped | 257 | offset | 44.540 | 43.996 | 44.425 |
| 307 | Uncapped | 263 | start | 43.670 | 45.391 | 42.916 |
| 307 | Uncapped | 263 | offset | 44.211 | 48.692 | 44.509 |
| 307 | 12,378 bytes | 257 | start | 50.094 | 48.935 | 49.187 |
| 307 | 12,378 bytes | 257 | offset | 52.600 | 49.868 | 49.440 |
| 307 | 12,378 bytes | 263 | start | 48.130 | 51.677 | 47.861 |
| 307 | 12,378 bytes | 263 | offset | 50.507 | 50.541 | 48.769 |
| 307 | 18,558 bytes | 257 | start | 49.107 | 43.907 | 45.995 |
| 307 | 18,558 bytes | 257 | offset | 47.529 | 46.823 | 46.959 |
| 307 | 18,558 bytes | 263 | start | 46.348 | 45.703 | 46.203 |
| 307 | 18,558 bytes | 263 | offset | 47.477 | 47.367 | 47.691 |
| 311 | Uncapped | 257 | start | 45.353 | 44.205 | 45.673 |
| 311 | Uncapped | 257 | offset | 46.453 | 48.473 | 45.745 |
| 311 | Uncapped | 263 | start | 49.211 | 44.848 | 48.192 |
| 311 | Uncapped | 263 | offset | 50.803 | 45.410 | 46.865 |
| 311 | 12,378 bytes | 257 | start | 49.139 | 52.133 | 49.379 |
| 311 | 12,378 bytes | 257 | offset | 50.922 | 51.489 | 48.954 |
| 311 | 12,378 bytes | 263 | start | 50.552 | 52.778 | 49.031 |
| 311 | 12,378 bytes | 263 | offset | 50.754 | 53.276 | 49.500 |
| 311 | 18,558 bytes | 257 | start | 46.889 | 50.133 | 47.504 |
| 311 | 18,558 bytes | 257 | offset | 49.059 | 47.002 | 47.136 |
| 311 | 18,558 bytes | 263 | start | 47.125 | 48.104 | 48.613 |
| 311 | 18,558 bytes | 263 | offset | 56.815 | 48.542 | 46.352 |
| 315 | Uncapped | 257 | start | 46.498 | 47.419 | 45.093 |
| 315 | Uncapped | 257 | offset | 50.049 | 46.603 | 53.275 |
| 315 | Uncapped | 263 | start | 46.623 | 45.406 | 44.660 |
| 315 | Uncapped | 263 | offset | 44.961 | 43.793 | 44.781 |
| 315 | 12,378 bytes | 257 | start | 54.812 | 50.885 | 56.402 |
| 315 | 12,378 bytes | 257 | offset | 59.256 | 52.333 | 56.489 |
| 315 | 12,378 bytes | 263 | start | 55.038 | 50.347 | 51.444 |
| 315 | 12,378 bytes | 263 | offset | 51.687 | 51.470 | 50.675 |
| 315 | 18,558 bytes | 257 | start | 55.015 | 53.523 | 49.031 |
| 315 | 18,558 bytes | 257 | offset | 48.358 | 48.511 | 48.554 |
| 315 | 18,558 bytes | 263 | start | 46.435 | 47.428 | 48.548 |
| 315 | 18,558 bytes | 263 | offset | 50.034 | 46.645 | 46.634 |
| 319 | Uncapped | 257 | start | 45.755 | 45.061 | 45.420 |
| 319 | Uncapped | 257 | offset | 45.550 | 46.729 | 45.587 |
| 319 | Uncapped | 263 | start | 46.463 | 46.622 | 46.023 |
| 319 | Uncapped | 263 | offset | 45.036 | 46.413 | 44.116 |
| 319 | 12,378 bytes | 257 | start | 51.374 | 51.828 | 51.523 |
| 319 | 12,378 bytes | 257 | offset | 51.928 | 53.560 | 50.440 |
| 319 | 12,378 bytes | 263 | start | 53.965 | 50.334 | 52.909 |
| 319 | 12,378 bytes | 263 | offset | 57.774 | 50.685 | 50.299 |
| 319 | 18,558 bytes | 257 | start | 46.291 | 47.731 | 51.919 |
| 319 | 18,558 bytes | 257 | offset | 49.813 | 49.118 | 46.255 |
| 319 | 18,558 bytes | 263 | start | 55.832 | 47.148 | 48.229 |
| 319 | 18,558 bytes | 263 | offset | 48.261 | 47.468 | 46.517 |

## Matched verification results

Each observation alternated the two readers within 15 groups of 24 decisions. The builds used the same flags, fixtures, warm files, and CPU within a pass. Encoded fixtures were reused across read modes in each pass. Fresh processes varied library load order across passes. Pass a ran on CPU 1. Pass b ran on CPU 1. Pass c ran on CPU 3. Pass d ran on CPU 2. Pass e ran on CPU 2. Pass f ran on CPU 3. Pass g ran on CPU 1. The five-vCPU host had a four-CPU cgroup budget, and the exact suites ran on CPU 0. The 12,378 bytes pool adds two complete cap-specific passes on CPUs 2 and 3, with all seven original sweeps included. The pooled ratio is the median of the baseline-to-candidate ratios across three seeds and all complete passes for that cap. Timing includes opening the file, hashing, membership, reads, framing, and replay. GCC 14.2.0 and Python 3.12.14 ran on an x86-64 KVM guest with an Intel Xeon Platinum 8573C.

Use the final reader returned by `compile_checks` with the same flags as the independent baseline. Build the verifier and bindings from `8285c93` separately and use this branch's fixtures for both builds. At the capped settings the prior controls are the interleaved and paired schedules, cold and same-period templates, and the crowded-anchor, repeated-row, pair, six-row, neighbor, later-separator, overlapping-period, tied-later-window, masked-witness, misleading-first-witness, misleading-later-witness, unresolved-third-window, moving-witness, misleading-scan, short-window-majority, tied-eight-row, tied-ten-row, empty-eight-row, empty-ten-row, sole-rival ten-row, one- or two-vote eight-row deficit, the one-, two-, and three-vote four-row deficit cases, the split four-row votes, the neutral four-row patterns, the positive four-row patterns, the shared later-witness patterns, the misleading intervening-witness patterns, the shared earlier and later witness patterns, the misleading sole later-witness patterns, the overlooked fitting later-witness patterns, the misleading later-rival intervening-window patterns, and the agreeing-rival patterns. The uncapped grid uses all earlier workloads.

| Rows per record | Read mode | First period | Changed-row pattern | #214, µs | Bounded overlap filter, µs | 61-bit ratio | 62-bit ratio | 63-bit ratio |
| --- | --- | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 307 | Uncapped | 257 | start | 81.923–84.461 | 46.310–47.342 | 1.790× | 1.785× | 1.826× |
| 307 | Uncapped | 257 | offset | 79.428–82.722 | 45.355–47.743 | 1.738× | 1.750× | 1.785× |
| 307 | Uncapped | 263 | start | 82.211–82.998 | 45.710–46.201 | 1.788× | 1.749× | 1.806× |
| 307 | Uncapped | 263 | offset | 81.575–82.376 | 45.476–46.647 | 1.775× | 1.761× | 1.761× |
| 311 | Uncapped | 257 | start | 82.160–85.303 | 45.458–47.703 | 1.812× | 1.755× | 1.810× |
| 311 | Uncapped | 257 | offset | 82.123–86.069 | 46.513–47.116 | 1.771× | 1.788× | 1.819× |
| 311 | Uncapped | 263 | start | 83.136–84.590 | 46.203–47.700 | 1.802× | 1.803× | 1.762× |
| 311 | Uncapped | 263 | offset | 81.032–84.400 | 46.082–47.760 | 1.777× | 1.757× | 1.746× |
| 315 | Uncapped | 257 | start | 83.220–84.974 | 46.561–47.808 | 1.812× | 1.759× | 1.790× |
| 315 | Uncapped | 257 | offset | 82.288–83.089 | 46.235–46.649 | 1.737× | 1.781× | 1.791× |
| 315 | Uncapped | 263 | start | 81.488–85.879 | 45.868–48.137 | 1.778× | 1.779× | 1.770× |
| 315 | Uncapped | 263 | offset | 81.096–85.534 | 46.739–48.581 | 1.777× | 1.762× | 1.768× |
| 319 | Uncapped | 257 | start | 83.783–85.851 | 46.003–47.058 | 1.735× | 1.766× | 1.805× |
| 319 | Uncapped | 257 | offset | 83.439–84.193 | 47.297–48.076 | 1.775× | 1.758× | 1.781× |
| 319 | Uncapped | 263 | start | 83.414–85.222 | 46.012–47.773 | 1.774× | 1.778× | 1.776× |
| 319 | Uncapped | 263 | offset | 83.543–83.744 | 46.881–47.287 | 1.786× | 1.788× | 1.811× |
| 307 | 12,378 bytes | 257 | start | 91.482–94.633 | 37.877–38.913 | 2.485× | 2.396× | 2.422× |
| 307 | 12,378 bytes | 257 | offset | 91.078–93.337 | 37.717–39.609 | 2.384× | 2.412× | 2.393× |
| 307 | 12,378 bytes | 263 | start | 90.856–93.625 | 37.626–38.132 | 2.441× | 2.481× | 2.405× |
| 307 | 12,378 bytes | 263 | offset | 91.651–95.587 | 37.672–39.867 | 2.389× | 2.403× | 2.457× |
| 311 | 12,378 bytes | 257 | start | 92.442–93.699 | 37.623–38.662 | 2.433× | 2.412× | 2.408× |
| 311 | 12,378 bytes | 257 | offset | 91.758–93.978 | 38.022–38.184 | 2.454× | 2.442× | 2.439× |
| 311 | 12,378 bytes | 263 | start | 92.020–95.048 | 37.839–38.813 | 2.448× | 2.450× | 2.457× |
| 311 | 12,378 bytes | 263 | offset | 92.577–93.899 | 37.777–39.477 | 2.440× | 2.445× | 2.476× |
| 315 | 12,378 bytes | 257 | start | 94.704–96.550 | 37.948–39.400 | 2.520× | 2.504× | 2.479× |
| 315 | 12,378 bytes | 257 | offset | 94.825–95.205 | 37.813–38.232 | 2.490× | 2.494× | 2.477× |
| 315 | 12,378 bytes | 263 | start | 94.133–94.421 | 38.056–38.180 | 2.498× | 2.500× | 2.482× |
| 315 | 12,378 bytes | 263 | offset | 94.648–95.941 | 38.043–38.624 | 2.464× | 2.468× | 2.503× |
| 319 | 12,378 bytes | 257 | start | 95.894–96.837 | 37.976–38.333 | 2.522× | 2.552× | 2.510× |
| 319 | 12,378 bytes | 257 | offset | 94.789–95.621 | 38.733–38.948 | 2.482× | 2.474× | 2.463× |
| 319 | 12,378 bytes | 263 | start | 94.299–94.606 | 37.835–38.922 | 2.493× | 2.518× | 2.444× |
| 319 | 12,378 bytes | 263 | offset | 93.231–97.767 | 38.252–38.822 | 2.489× | 2.470× | 2.489× |
| 307 | 18,558 bytes | 257 | start | 88.377–88.878 | 39.955–41.026 | 2.195× | 2.215× | 2.186× |
| 307 | 18,558 bytes | 257 | offset | 87.840–90.526 | 39.776–41.311 | 2.145× | 2.214× | 2.205× |
| 307 | 18,558 bytes | 263 | start | 86.518–88.220 | 39.905–40.168 | 2.197× | 2.194× | 2.164× |
| 307 | 18,558 bytes | 263 | offset | 86.977–88.618 | 40.033–40.958 | 2.177× | 2.180× | 2.129× |
| 311 | 18,558 bytes | 257 | start | 87.517–89.000 | 40.220–40.555 | 2.161× | 2.195× | 2.149× |
| 311 | 18,558 bytes | 257 | offset | 88.248–90.694 | 40.780–42.038 | 2.201× | 2.193× | 2.187× |
| 311 | 18,558 bytes | 263 | start | 87.446–88.298 | 40.546–41.117 | 2.180× | 2.144× | 2.161× |
| 311 | 18,558 bytes | 263 | offset | 86.760–89.013 | 40.536–42.261 | 2.194× | 2.193× | 2.180× |
| 315 | 18,558 bytes | 257 | start | 88.072–90.677 | 40.401–40.873 | 2.184× | 2.186× | 2.177× |
| 315 | 18,558 bytes | 257 | offset | 87.656–89.693 | 40.992–41.678 | 2.133× | 2.193× | 2.196× |
| 315 | 18,558 bytes | 263 | start | 87.953–90.636 | 40.890–41.020 | 2.225× | 2.185× | 2.208× |
| 315 | 18,558 bytes | 263 | offset | 88.433–91.408 | 40.517–41.214 | 2.195× | 2.236× | 2.170× |
| 319 | 18,558 bytes | 257 | start | 88.416–91.356 | 40.717–41.431 | 2.135× | 2.165× | 2.184× |
| 319 | 18,558 bytes | 257 | offset | 89.270–91.166 | 40.397–41.132 | 2.187× | 2.232× | 2.188× |
| 319 | 18,558 bytes | 263 | start | 88.029–91.914 | 40.834–42.197 | 2.183× | 2.213× | 2.144× |
| 319 | 18,558 bytes | 263 | offset | 88.370–92.395 | 40.629–41.377 | 2.168× | 2.172× | 2.207× |

All 144 target cells reached **1.735–2.552×** pooled throughput. The lowest of 5,151 pooled prior controls was 0.9528×. The lowest individual control median was 0.692×. Of 39,345 individual control medians, 2,735 fell below 0.95×. The minimum came from pass e, uncapped, `refresh97-all-leading-periods-offset` at 62 bits. That cell pooled to 0.9847×.

After seven complete sweeps, the `none160263-all-leading-periods-offset` control at 62 bits and 12,378 bytes pooled to 0.9475×. Two further complete 12,378-byte sweeps were added to that cap, with all seven original sweeps retained. That cell pooled to 0.9701× across nine sweeps.

| Read mode | Prior control cells | Lowest pooled ratio vs. #214 | Workload at the minimum |
| --- | ---: | ---: | --- |
| Uncapped | 1,863 | 0.953× | `span136263-all-leading-periods-start`, 63 bits |
| 12,378 bytes | 1,644 | 0.956× | `both263-all-leading-periods-offset`, 63 bits |
| 18,558 bytes | 1,644 | 0.955× | `sweep160257-all-leading-periods-start`, 62 bits |

## Selection and exact proof

For these short overlaps, the later witness cannot be sampled. The selector checks the existing nomination against the four-change aligned overlap budget. If it fails, the sole fitting corroborated period may replace it. When both periods fit or neither fits, the original nomination is retained. The 320-row path still reaches the later witness and preserves its selection.

The overlap comparison uses exact aligned rows. Arithmetic verification of the full seed and changed rows remains required before retaining a period.

## Verification and limits

All 4,032 instrumented UBSan target decisions agreed with affine replay at read caps of 0, 37, 12,378, and 18,558 bytes. The 1,728 paired direct probes covered the sole fit and both ties across all seeds and held periods. All 144 paired 320-row probes reached the later witness and selected the intended period in both builds.

Instrumentation checked rejected hints with stream state preserved, shorter recurrences, both retained slots, one proof attempt per refill, the 24,720-byte staging array, and 18 partial-pipe cases. All four target sizes exercised overlapping unread bytes in the uncapped mode. Both retained slots were exercised at each of the three timing caps.

All 15,453 prior stream decisions and instrumented counters matched PR #214. All 108 prior streams with seven retained replay differences continued to exercise that path. All 53 repository and tracking-tool unit tests passed.

The full uncapped UBSan replay suite passed. Run it with this command.

```sh
python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py \
    --read-ahead --sanitize --checks-only
```

The timings describe synthetic 307–319-row records at the tested caps and field widths. The 320-row case was an exact control. Ratios compare the same fixtures within each matched sweep. The target-only pilot used fewer repetitions and was excluded from the pooled results.

## Next checkpoint

Construct 320-, 321-, 322-, and 323-row streams where the earlier witness uniquely nominates the intended period and the later witness uniquely nominates the rival. Require both candidates to pass the initial corroboration windows, and verify that the deciding window cannot fit between the two witnesses. Check the neighboring 324-row boundary and capture the PR #215 baseline before changing selection.
