# Exact retention when a fitting later witness is overlooked

Row 186 matches both periods, and row 217 uniquely nominates the intended period. Rows 202 and 171 independently match both periods or miss both periods. The intended period has four exact overlap differences and the rival has more than four. The checked-in reader can keep the preferred period after the shared earlier match even when the sole later nominee fits exactly.

## Baseline and acceptance criteria

Independently verify 2,304 records and capture the PR #211 baseline before changing the selector. The 144 timing cells cover four witness patterns, both orders of periods 257 and 263, both changed-row patterns, 61–63-bit fields, and caps of 0, 12,378, and 18,558 bytes. Require at least 1.25× pooled target throughput and 0.95× per pooled prior control. The prior controls include all 144 misleading sole later-witness cells from PR #211. Preserve the preferred nomination on both ties, the full proof, both retained slots, one proof attempt per refill, and 24,720 staging bytes.

## Baseline observations

All 2,304 records matched the shared earlier and intervening windows, the sole fitting later nominee, and exact overlap bounds. Every stream passed affine replay. Comparing distinct records of one template found four, five, and six retained replay differences for zero, one, and two shared misses.

All 576 direct PR #211 probes kept the preferred period, including 432 rival nominations. The independent UBSan build matched affine replay on 2,160 decisions across all three caps.

Build the PR #211 verifier at `f2e31eb` separately using the final reader from `compile_checks` with reciprocal division and membership, exceptional reciprocal checks, tangent caching, segment policy, streaming, and read-ahead. Use seeds 133–135 and this branch's fixtures. Cell medians pool the three seed medians from 15 groups of eight decisions with rotating reader order. Timing used CPU 2, GCC 14.2.0, and Python 3.12.14 on an Intel Xeon Platinum 8573C.

The 144 cell medians ranged from 44.724 to 60.862 µs per 16-record stream.

| Shared outcomes at 202 and 171 | Read cap | First period | Changed-row pattern | 61 bits, µs | 62 bits, µs | 63 bits, µs |
| --- | --- | ---: | --- | ---: | ---: | ---: |
| match, match | Uncapped | 257 | start | 46.240 | 46.320 | 46.330 |
| match, match | Uncapped | 257 | offset | 46.820 | 44.724 | 46.258 |
| match, match | Uncapped | 263 | start | 48.280 | 53.929 | 49.749 |
| match, match | Uncapped | 263 | offset | 48.803 | 48.921 | 48.019 |
| match, match | 12,378 bytes | 257 | start | 50.578 | 49.404 | 49.033 |
| match, match | 12,378 bytes | 257 | offset | 50.759 | 49.749 | 49.790 |
| match, match | 12,378 bytes | 263 | start | 55.240 | 60.862 | 56.254 |
| match, match | 12,378 bytes | 263 | offset | 55.818 | 55.328 | 53.986 |
| match, match | 18,558 bytes | 257 | start | 47.834 | 47.943 | 48.363 |
| match, match | 18,558 bytes | 257 | offset | 48.729 | 47.406 | 47.385 |
| match, match | 18,558 bytes | 263 | start | 52.373 | 53.669 | 54.260 |
| match, match | 18,558 bytes | 263 | offset | 53.629 | 53.100 | 52.769 |
| match, miss | Uncapped | 257 | start | 47.278 | 46.129 | 49.392 |
| match, miss | Uncapped | 257 | offset | 46.516 | 46.466 | 46.978 |
| match, miss | Uncapped | 263 | start | 48.596 | 48.012 | 50.878 |
| match, miss | Uncapped | 263 | offset | 48.725 | 48.145 | 50.167 |
| match, miss | 12,378 bytes | 257 | start | 52.552 | 50.578 | 56.980 |
| match, miss | 12,378 bytes | 257 | offset | 50.231 | 50.688 | 50.910 |
| match, miss | 12,378 bytes | 263 | start | 56.670 | 55.279 | 57.907 |
| match, miss | 12,378 bytes | 263 | offset | 56.409 | 55.078 | 56.535 |
| match, miss | 18,558 bytes | 257 | start | 48.491 | 48.502 | 50.107 |
| match, miss | 18,558 bytes | 257 | offset | 48.694 | 48.056 | 48.325 |
| match, miss | 18,558 bytes | 263 | start | 53.354 | 53.426 | 52.785 |
| match, miss | 18,558 bytes | 263 | offset | 53.042 | 53.921 | 55.371 |
| miss, match | Uncapped | 257 | start | 46.398 | 46.882 | 46.453 |
| miss, match | Uncapped | 257 | offset | 46.617 | 46.398 | 47.146 |
| miss, match | Uncapped | 263 | start | 54.478 | 49.020 | 47.485 |
| miss, match | Uncapped | 263 | offset | 48.283 | 53.018 | 47.775 |
| miss, match | 12,378 bytes | 257 | start | 50.508 | 50.541 | 51.660 |
| miss, match | 12,378 bytes | 257 | offset | 50.694 | 51.644 | 51.097 |
| miss, match | 12,378 bytes | 263 | start | 55.406 | 55.941 | 55.883 |
| miss, match | 12,378 bytes | 263 | offset | 56.922 | 58.182 | 54.788 |
| miss, match | 18,558 bytes | 257 | start | 49.115 | 49.096 | 48.876 |
| miss, match | 18,558 bytes | 257 | offset | 49.726 | 48.782 | 49.465 |
| miss, match | 18,558 bytes | 263 | start | 57.431 | 53.125 | 56.301 |
| miss, match | 18,558 bytes | 263 | offset | 53.273 | 58.132 | 52.948 |
| miss, miss | Uncapped | 257 | start | 46.198 | 49.565 | 46.958 |
| miss, miss | Uncapped | 257 | offset | 46.975 | 46.619 | 46.215 |
| miss, miss | Uncapped | 263 | start | 50.157 | 49.021 | 50.397 |
| miss, miss | Uncapped | 263 | offset | 48.448 | 48.956 | 48.123 |
| miss, miss | 12,378 bytes | 257 | start | 51.487 | 51.917 | 51.531 |
| miss, miss | 12,378 bytes | 257 | offset | 51.394 | 50.836 | 50.779 |
| miss, miss | 12,378 bytes | 263 | start | 55.339 | 55.411 | 56.096 |
| miss, miss | 12,378 bytes | 263 | offset | 55.429 | 56.677 | 56.271 |
| miss, miss | 18,558 bytes | 257 | start | 48.348 | 50.075 | 49.465 |
| miss, miss | 18,558 bytes | 257 | offset | 48.769 | 48.210 | 49.028 |
| miss, miss | 18,558 bytes | 263 | start | 55.080 | 52.454 | 53.547 |
| miss, miss | 18,558 bytes | 263 | offset | 51.091 | 57.396 | 52.956 |

## Matched verification results

Each observation alternated the two readers within 15 groups of 24 decisions. The builds used the same flags, fixtures, warm files, and CPU within a pass. Encoded fixtures were reused across read modes in each pass. Fresh processes varied library load order across passes. Passes a and b ran on CPU 1. Passes d and e ran on CPU 2. Passes f and g ran on CPU 3. Pass c ran on CPU 3. The five-vCPU host had a four-CPU cgroup budget, and the parallel exact suites initially shared CPU 0. The pooled ratio is the median of the baseline-to-candidate ratios across three seeds and all complete passes for that cap. Timing includes opening the file, hashing, membership, reads, framing, and replay. GCC 14.2.0 and Python 3.12.14 ran on an x86-64 KVM guest with an Intel Xeon Platinum 8573C.

Use the final reader returned by `compile_checks` with the same flags as the independent baseline. Build the verifier and bindings from `f2e31eb` separately and use this branch's fixtures for both builds. At the capped settings the prior controls are the interleaved and paired schedules, cold and same-period templates, and the crowded-anchor, repeated-row, pair, six-row, neighbor, later-separator, overlapping-period, tied-later-window, masked-witness, misleading-first-witness, misleading-later-witness, unresolved-third-window, moving-witness, misleading-scan, short-window-majority, tied-eight-row, tied-ten-row, empty-eight-row, empty-ten-row, sole-rival ten-row, one- or two-vote eight-row deficit, the one-, two-, and three-vote four-row deficit cases, the split four-row votes, the neutral four-row patterns, the positive four-row patterns, the shared later-witness patterns, the misleading intervening-witness patterns, the shared earlier and later witness patterns, and the misleading sole later-witness patterns. The uncapped grid uses all earlier workloads.

| Shared outcomes at 202 and 171 | Read mode | First period | Changed-row pattern | #211, µs | Bounded overlap filter, µs | 61-bit ratio | 62-bit ratio | 63-bit ratio |
| --- | --- | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| match, match | Uncapped | 257 | start | 82.579–84.503 | 47.111–48.417 | 1.723× | 1.743× | 1.720× |
| match, match | Uncapped | 257 | offset | 83.317–85.106 | 46.851–48.240 | 1.799× | 1.737× | 1.748× |
| match, match | Uncapped | 263 | start | 89.575–91.588 | 45.917–48.002 | 1.914× | 1.906× | 1.882× |
| match, match | Uncapped | 263 | offset | 89.170–91.296 | 46.913–47.967 | 1.901× | 1.914× | 1.911× |
| match, miss | Uncapped | 257 | start | 82.570–84.799 | 48.062–50.456 | 1.726× | 1.678× | 1.700× |
| match, miss | Uncapped | 257 | offset | 82.910–84.606 | 47.852–49.105 | 1.691× | 1.738× | 1.746× |
| match, miss | Uncapped | 263 | start | 90.067–92.610 | 47.676–49.031 | 1.884× | 1.848× | 1.866× |
| match, miss | Uncapped | 263 | offset | 89.307–94.032 | 47.940–50.306 | 1.872× | 1.874× | 1.850× |
| miss, match | Uncapped | 257 | start | 82.133–86.172 | 48.055–49.090 | 1.735× | 1.704× | 1.711× |
| miss, match | Uncapped | 257 | offset | 82.252–83.914 | 47.779–49.070 | 1.721× | 1.703× | 1.710× |
| miss, match | Uncapped | 263 | start | 90.922–93.309 | 48.852–50.077 | 1.888× | 1.859× | 1.844× |
| miss, match | Uncapped | 263 | offset | 89.192–91.868 | 47.611–49.433 | 1.856× | 1.896× | 1.852× |
| miss, miss | Uncapped | 257 | start | 82.733–85.449 | 48.895–49.880 | 1.712× | 1.710× | 1.690× |
| miss, miss | Uncapped | 257 | offset | 82.187–85.505 | 48.487–49.263 | 1.709× | 1.703× | 1.714× |
| miss, miss | Uncapped | 263 | start | 90.596–93.021 | 48.522–50.419 | 1.841× | 1.822× | 1.860× |
| miss, miss | Uncapped | 263 | offset | 91.795–92.969 | 49.628–50.345 | 1.844× | 1.845× | 1.843× |
| match, match | 12,378 bytes | 257 | start | 89.761–90.490 | 40.120–40.504 | 2.278× | 2.262× | 2.261× |
| match, match | 12,378 bytes | 257 | offset | 90.363–90.962 | 39.248–40.188 | 2.297× | 2.249× | 2.296× |
| match, match | 12,378 bytes | 263 | start | 105.067–109.023 | 39.843–40.086 | 2.698× | 2.671× | 2.696× |
| match, match | 12,378 bytes | 263 | offset | 106.487–108.059 | 39.060–40.459 | 2.720× | 2.723× | 2.715× |
| match, miss | 12,378 bytes | 257 | start | 91.092–94.190 | 40.346–42.062 | 2.218× | 2.240× | 2.210× |
| match, miss | 12,378 bytes | 257 | offset | 89.859–92.419 | 40.393–42.695 | 2.217× | 2.139× | 2.237× |
| match, miss | 12,378 bytes | 263 | start | 107.855–108.117 | 41.011–41.921 | 2.591× | 2.575× | 2.601× |
| match, miss | 12,378 bytes | 263 | offset | 104.773–109.059 | 41.250–41.364 | 2.584× | 2.608× | 2.575× |
| miss, match | 12,378 bytes | 257 | start | 90.722–93.870 | 41.475–41.996 | 2.262× | 2.225× | 2.204× |
| miss, match | 12,378 bytes | 257 | offset | 91.630–92.801 | 40.957–41.263 | 2.266× | 2.234× | 2.216× |
| miss, match | 12,378 bytes | 263 | start | 106.712–109.979 | 40.715–41.981 | 2.608× | 2.572× | 2.547× |
| miss, match | 12,378 bytes | 263 | offset | 105.730–110.949 | 40.411–41.514 | 2.616× | 2.597× | 2.579× |
| miss, miss | 12,378 bytes | 257 | start | 92.589–93.096 | 40.985–42.464 | 2.218× | 2.187× | 2.192× |
| miss, miss | 12,378 bytes | 257 | offset | 91.146–92.922 | 41.019–41.390 | 2.208× | 2.214× | 2.175× |
| miss, miss | 12,378 bytes | 263 | start | 105.597–111.062 | 41.559–42.261 | 2.585× | 2.565× | 2.532× |
| miss, miss | 12,378 bytes | 263 | offset | 106.830–108.921 | 41.818–42.486 | 2.524× | 2.566× | 2.525× |
| match, match | 18,558 bytes | 257 | start | 85.432–87.132 | 40.341–40.843 | 2.134× | 2.182× | 2.126× |
| match, match | 18,558 bytes | 257 | offset | 86.015–87.844 | 40.522–40.998 | 2.123× | 2.115× | 2.167× |
| match, match | 18,558 bytes | 263 | start | 96.779–99.726 | 40.034–41.363 | 2.442× | 2.365× | 2.439× |
| match, match | 18,558 bytes | 263 | offset | 98.057–100.260 | 40.364–41.118 | 2.457× | 2.405× | 2.400× |
| match, miss | 18,558 bytes | 257 | start | 86.696–87.884 | 41.624–41.985 | 2.086× | 2.095× | 2.070× |
| match, miss | 18,558 bytes | 257 | offset | 87.520–88.321 | 41.825–42.778 | 2.047× | 2.007× | 2.068× |
| match, miss | 18,558 bytes | 263 | start | 96.697–100.954 | 40.569–42.838 | 2.372× | 2.338× | 2.355× |
| match, miss | 18,558 bytes | 263 | offset | 98.293–101.040 | 41.654–42.459 | 2.358× | 2.329× | 2.376× |
| miss, match | 18,558 bytes | 257 | start | 86.673–88.692 | 41.328–42.731 | 2.113× | 2.125× | 2.039× |
| miss, match | 18,558 bytes | 257 | offset | 86.182–89.180 | 41.451–42.329 | 2.068× | 2.102× | 2.121× |
| miss, match | 18,558 bytes | 263 | start | 95.738–101.499 | 40.319–42.962 | 2.366× | 2.310× | 2.343× |
| miss, match | 18,558 bytes | 263 | offset | 97.751–99.114 | 41.546–43.037 | 2.338× | 2.361× | 2.369× |
| miss, miss | 18,558 bytes | 257 | start | 87.847–88.971 | 42.166–43.107 | 2.097× | 2.062× | 2.091× |
| miss, miss | 18,558 bytes | 257 | offset | 87.842–88.468 | 41.705–42.127 | 2.083× | 2.085× | 2.098× |
| miss, miss | 18,558 bytes | 263 | start | 99.387–102.811 | 42.261–43.992 | 2.314× | 2.360× | 2.305× |
| miss, miss | 18,558 bytes | 263 | offset | 96.342–101.606 | 41.769–42.311 | 2.296× | 2.395× | 2.322× |

All 144 target cells reached **1.678–2.723×** pooled throughput. The lowest pooled control was 0.9572×. The lowest individual control median was 0.628× in sweep c for the uncapped 61-bit `decisionmatch263-all-leading-periods-offset` cell. That cell reached 0.9938× across all seven sweeps. Of 33,033 individual control medians, 1,576 fell below 0.95×.

| Read mode | Prior control cells | Lowest pooled ratio vs. #211 | Workload at the minimum |
| --- | ---: | ---: | --- |
| Uncapped | 1719 | 0.964× | `positiveearlymissmiss263-all-leading-periods-offset`, 62 bits |
| 12,378 bytes | 1500 | 0.957× | `scan148257-all-leading-periods-start`, 62 bits |
| 18,558 bytes | 1500 | 0.964× | `full148263-all-leading-periods-start`, 63 bits |

## Selection and exact proof

An earlier shared match leaves a preferred period. When the distinct sole later nominee fits the exact overlap, check the preferred period against the same four-change budget. If the preferred period also fits, it keeps its nomination. If it fails, select the fitting later nominee. When the later nominee fails, the selector uses the existing overlap fallback, preserving the preferred period in the two-candidate neither-fit case.

The overlap comparison is exact row equality over each period's full available overlap. The chosen seed and changed rows still require independent arithmetic proof before retention. These fixtures exercise four, five, or six retained replay differences depending on the intervening shared misses, within the existing seven-row budget.

## Verification and limits

The instrumented UBSan reader agreed with affine replay on 4,032 target decisions across all seeds and read caps of 0, 37, 12,378, and 18,558 bytes. Instrumentation passed both overlap ties, full seed and changed-row proof, invalid rows, shorter recurrences, rejected hints, partial pipes, both retained slots, one proof attempt per refill, and the 24,720-byte staging array. It exercised overlapping unread bytes at caps 0 and 18,558. A further 576 neither-fit probes preserved the baseline nomination across both retained preferences. All 53 repository unit tests passed.

All 14,157 prior stream decisions and all pre-existing instrumented counters matched PR #211. All 108 prior streams that used seven-difference retained replay still exercised that path. The dedicated target and tie controls supplied coverage of the new preferred-overlap check.

The full uncapped UBSan suite passed at all three field widths. Run it with the following command.

```sh
python3 research/prime-field-ecdlp-followups/wide-certificate-streaming.py \
    --read-ahead --sanitize --checks-only
```

The throughput results describe synthetic 512-row streams at the tested field widths, period schedules, and read request limits. Ratios compare the two readers within each matched sweep. Absolute latencies varied between the standalone baseline and matched measurements.

## Next checkpoint

Let row 186 nominate the intended period and row 217 nominate the rival. Make either intervening window favor the later rival while the other is shared. Independently verify the overlap bounds and capture the 144-cell baseline before refining that path.
